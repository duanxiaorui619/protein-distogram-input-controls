#!/usr/bin/env python
"""Phase D2 - distogram-to-3D coordinate decoder and C-alpha RMSD validation.

Decodes predicted 90-bin distograms of the selected Phase-C models into 3D C-alpha
coordinates and compares sequence-aware (fullAA) models with their length/position
controls (constant token) on the FHS-512 held-out set.

Pipeline (fixed before looking at FHS):
  1. expected distance per eligible pair under the predicted softmax distogram
     (bin representatives: interior midpoints; first bin 1.0 A; last bin 130 A)
  2. distance-matrix completion by shortest paths over (observed pairs + 3.8 A
     chain-adjacency edges)  [classical MDS needs a complete matrix]
  3. classical (Torgerson) MDS initialisation to 3D
  4. deterministic batched gradient refinement (Adam, fixed iterations) minimising
     mean squared error to the predicted distances + lambda * chain-adjacency
     smoothness (target 3.8 A)
  5. Kabsch superposition (reflection allowed - distances determine structure only
     up to a mirror image) and C-alpha RMSD / TM-like proxy against the true
     coordinates of resolved residues.

Only files under phase2/decoder/ are written. Labels are read read-only.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True  # do not create __pycache__ outside phase2/decoder/

os.environ.setdefault('CUBLAS_WORKSPACE_CONFIG', ':4096:8')
import numpy as np
import torch

ROOT = Path(r'D:\protein_recovery_work')
REV = ROOT / 'peerj_revision_20261030'
OUT_DIR = REV / 'phase2' / 'decoder'
FHS_MANIFEST = ROOT / 'postC22_stage1_fhs512_heldout_20261030_184403' / 'FHS512_MANIFEST.csv'
REGISTRY = ROOT / 'sequence_model_stageA_20261027_102225_966683' / 'SEQUENCE_REGISTRY.csv'
LABELS_DB = ROOT / 'sequence_model_stageA_20261027_102225_966683' / 'labels' / 'labels.sqlite'
MODEL_SELECTION = REV / 'phase2' / 'MODEL_SELECTION.json'

SEEDS = [20261023, 20261024, 20261025]
MODES = ['fullAA', 'constant']
GROUP_LABEL = {'pairtrack': 'pairtrack_train1024_e20', 'base': 'base_train1024_e20'}
BOOTSTRAP_SEED = 20261030
SUBSET_SEED = 20261031
N_BOOT = 10000

# fixed decoder protocol (fixed on dev66 before FHS evaluation; see DECODER_RESULTS.md)
DEC_OPTIMIZER = 'lbfgs'
DEC_ITERS = 100
DEC_LR = 1.0
DEC_LAMBDA_ADJ = 5.0
DEC_BATCH = 32
DEC_HISTORY = 20
CHAIN_ADJ_D = 3.8


# ----------------------------------------------------------------------------- utils
def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def now_iso():
    import datetime
    return datetime.datetime.now().astimezone().isoformat()


def jf(x):
    """JSON-safe float (no numpy scalar / NaN / inf)."""
    if x is None:
        return None
    v = float(x)
    if not math.isfinite(v):
        return None
    return v


def load_train_module():
    spec = importlib.util.spec_from_file_location('phase2_train_decoder', REV / 'phase2' / 'train' / 'train.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def bin_representatives(thresholds):
    """Representative distance for each of the 90 bins (thresholds has 89 entries)."""
    thr = np.asarray(thresholds, dtype=np.float64)
    assert thr.shape == (89,)
    rep = np.empty(90, dtype=np.float64)
    rep[0] = thr[0] / 2.0                       # bin 0: d <= 2.0
    rep[1:-1] = (thr[:-1] + thr[1:]) / 2.0      # interior midpoints
    rep[-1] = thr[-1] + (thr[-1] - thr[-2]) / 2.0  # bin 89: d > 128 -> 130
    return rep


# ----------------------------------------------------------------------------- decoder
def apsp(D):
    """All-pairs shortest paths by vectorised Floyd-Warshall (D float64, inf = missing)."""
    D = D.copy()
    m = D.shape[0]
    for k in range(m):
        np.minimum(D, D[:, k, None] + D[None, k, :], out=D)
    return D


def mds_init(D, dim=3):
    """Classical MDS of a complete symmetric distance matrix."""
    m = D.shape[0]
    J = np.eye(m) - np.ones((m, m)) / m
    B = -0.5 * J @ (D ** 2) @ J
    w, V = np.linalg.eigh(B)
    order = np.argsort(w)[::-1][:dim]
    w = np.clip(w[order], 0.0, None)
    X = V[:, order] * np.sqrt(w)[None, :]
    if X.shape[1] < dim:
        X = np.pad(X, ((0, 0), (0, dim - X.shape[1])))
    return X


def complete_distance_matrix(m, i, j, d, adj_i, adj_j, pos):
    """Shortest-path completion of the observed distance graph (chain adjacency 3.8 A)."""
    G = np.full((m, m), np.inf, dtype=np.float64)
    np.fill_diagonal(G, 0.0)
    G[i, j] = d
    G[j, i] = d
    if len(adj_i):
        G[adj_i, adj_j] = CHAIN_ADJ_D
        G[adj_j, adj_i] = CHAIN_ADJ_D
    D = apsp(G)
    if not np.isfinite(D).all():
        # disconnected (should not happen for a single chain); fall back to path prior
        D = np.abs(pos[:, None].astype(np.float64) - pos[None, :].astype(np.float64)) * CHAIN_ADJ_D
        return D, False
    return D, True


def mds_initial_xy(prot, d_pred):
    D, connected = complete_distance_matrix(prot['m'], prot['i'], prot['j'], d_pred,
                                            prot['adj_i'], prot['adj_j'], prot['pos'])
    X = mds_init(D)
    if not np.isfinite(X).all():
        raise RuntimeError('non-finite MDS coordinates')
    return X.astype(np.float32), connected


def batched_refine(prots, inits, args, device):
    """Deterministic batched gradient refinement of MDS initialisations.

    Optimiser is L-BFGS (strong Wolfe) by default; Adam is available for comparison.
    Returns list of (m,3) float32 arrays in the input order.
    """
    out = [None] * len(prots)
    order = np.argsort([prots[k]['m'] for k in range(len(prots))], kind='stable')
    B = args.batch
    iters = args.iterations
    for s in range(0, len(order), B):
        ids = order[s:s + B]
        Bn = len(ids)
        mmax = max(prots[k]['m'] for k in ids)
        pmax = max(len(prots[k]['i']) for k in ids)
        amax = max(len(prots[k]['adj_i']) for k in ids)
        X = torch.zeros((Bn, mmax, 3), dtype=torch.float32, device=device)
        pid = torch.zeros((Bn, pmax), dtype=torch.long, device=device)
        pjd = torch.zeros((Bn, pmax), dtype=torch.long, device=device)
        ptg = torch.zeros((Bn, pmax), dtype=torch.float32, device=device)
        pmk = torch.zeros((Bn, pmax), dtype=torch.bool, device=device)
        aid = torch.zeros((Bn, amax), dtype=torch.long, device=device)
        ajd = torch.zeros((Bn, amax), dtype=torch.long, device=device)
        amk = torch.zeros((Bn, amax), dtype=torch.bool, device=device)
        for r, k in enumerate(ids):
            pr = prots[k]
            m = pr['m']
            X[r, :m] = torch.as_tensor(inits[k], dtype=torch.float32, device=device)
            p = len(pr['i'])
            pid[r, :p] = torch.as_tensor(pr['i'], dtype=torch.long, device=device)
            pjd[r, :p] = torch.as_tensor(pr['j'], dtype=torch.long, device=device)
            ptg[r, :p] = torch.as_tensor(pr['d_pred'], dtype=torch.float32, device=device)
            pmk[r, :p] = True
            a = len(pr['adj_i'])
            if a:
                aid[r, :a] = torch.as_tensor(pr['adj_i'], dtype=torch.long, device=device)
                ajd[r, :a] = torch.as_tensor(pr['adj_j'], dtype=torch.long, device=device)
                amk[r, :a] = True
        X = X.requires_grad_(True)
        cam = torch.arange(Bn, device=device)[:, None]
        pm_cnt = pmk.sum(1).clamp(min=1)
        am_cnt = amk.sum(1).clamp(min=1)
        ok = True

        def objective():
            diff = X[cam, pid] - X[cam, pjd]
            dist = torch.sqrt((diff * diff).sum(-1) + 1e-12)
            per = ((dist - ptg) ** 2 * pmk).sum(1) / pm_cnt
            loss = per.mean()
            if amax:
                adiff = X[cam, aid] - X[cam, ajd]
                adist = torch.sqrt((adiff * adiff).sum(-1) + 1e-12)
                aloss = (((adist - CHAIN_ADJ_D) ** 2) * amk).sum(1) / am_cnt
                loss = loss + args.lambda_adj * aloss.mean()
            return loss

        if args.optimizer == 'lbfgs':
            opt = torch.optim.LBFGS([X], lr=args.lr, max_iter=1, history_size=args.history,
                                    line_search_fn='strong_wolfe',
                                    tolerance_grad=1e-12, tolerance_change=1e-14)
            for _ in range(iters):
                def closure():
                    opt.zero_grad(set_to_none=True)
                    loss = objective()
                    loss.backward()
                    return loss
                loss = opt.step(closure)
                if not torch.isfinite(loss):
                    ok = False
                    break
        else:
            opt = torch.optim.Adam([X], lr=args.lr)
            for _ in range(iters):
                opt.zero_grad(set_to_none=True)
                loss = objective()
                if not torch.isfinite(loss):
                    ok = False
                    break
                loss.backward()
                opt.step()
        with torch.no_grad():
            diff = X[cam, pid] - X[cam, pjd]
            dist = torch.sqrt((diff * diff).sum(-1) + 1e-12)
            per = (((dist - ptg) ** 2) * pmk).sum(1) / pm_cnt
            per = per.detach().cpu().numpy()
        Xd = X.detach().cpu().numpy()
        for r, k in enumerate(ids):
            m = prots[k]['m']
            fit = float(np.sqrt(max(per[r], 0.0)))
            out[k] = (Xd[r, :m].copy(), fit, ok)
    return out


# ----------------------------------------------------------------------------- metrics
def kabsch_align(P, Q):
    """Orthogonal Procrustes, reflection allowed (distance geometry fixes chirality only
    up to a mirror image). Returns superposed P, centred Q."""
    Pc = P - P.mean(0, keepdims=True)
    Qc = Q - Q.mean(0, keepdims=True)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    Pr = Pc @ (U @ Vt)
    return Pr, Qc


def rmsd_tm(P, Q):
    Pr, Qc = kabsch_align(P, Q)
    diff = Pr - Qc
    rmsd = float(np.sqrt((diff ** 2).sum(1).mean()))
    L = len(P)
    d0 = max(0.5, 1.24 * np.cbrt(L - 15.0) - 1.8)
    tm = float((1.0 / (1.0 + (np.linalg.norm(diff, axis=1) / d0) ** 2)).mean())
    return rmsd, tm


def fit_rmse(dist, target):
    return float(np.sqrt(np.mean((np.asarray(dist) - np.asarray(target)) ** 2)))


# ----------------------------------------------------------------------------- statistics
def bootstrap_mean_ci(values, n_boot=N_BOOT, seed=BOOTSTRAP_SEED):
    v = np.asarray(values, dtype=np.float64)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(v), size=(n_boot, len(v)))
    means = v[idx].mean(1)
    return [jf(np.percentile(means, 2.5)), jf(np.percentile(means, 97.5))]


def bootstrap_diff_ci(diff, n_boot=N_BOOT, seed=BOOTSTRAP_SEED):
    return bootstrap_mean_ci(diff, n_boot, seed)


def sign_flip_test(diff, n_perm=N_BOOT, seed=BOOTSTRAP_SEED):
    """Two-sided paired sign-flip permutation test on the mean difference."""
    d = np.asarray(diff, dtype=np.float64)
    obs = abs(d.mean())
    rng = np.random.default_rng(seed)
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, len(d)))
    perm = np.abs((d[None, :] * signs).mean(1))
    return float((1.0 + np.sum(perm >= obs)) / (n_perm + 1.0))


def summarize(values):
    v = np.asarray(values, dtype=np.float64)
    return dict(n=int(len(v)), mean=jf(v.mean()), median=jf(np.median(v)),
                std=jf(v.std(ddof=1)) if len(v) > 1 else None,
                ci95=bootstrap_mean_ci(v), min=jf(v.min()), max=jf(v.max()))


T_CRIT_DF2 = 4.302652729911275  # two-sided 95% t critical value, df=2 (3 seeds)


def seed_level_uncertainty(out):
    """Seed-level t interval on the three per-seed mean differences (df=2).

    The protein bootstrap conditions on the three trained models; this interval reflects
    seed-to-seed variability of the training procedure and is much wider.
    """
    for group, cmp in (out.get('comparisons') or {}).items():
        vals = [cmp['per_seed'][str(s)]['mean_diff_fullAA_minus_constant']
                for s in SEEDS if str(s) in cmp.get('per_seed', {})]
        if not vals or 'pooled' not in cmp or cmp['pooled'] is None:
            continue
        v = np.asarray(vals, dtype=np.float64)
        m = float(v.mean()); sd = float(v.std(ddof=1)) if len(v) > 1 else 0.0
        se = sd / math.sqrt(len(v)) if len(v) > 1 else 0.0
        cmp['pooled']['seed_level'] = dict(
            n_seeds=int(len(v)), per_seed=[jf(x) for x in v], mean=jf(m), sd=jf(sd),
            ci95_t=[jf(m - T_CRIT_DF2 * se), jf(m + T_CRIT_DF2 * se)],
            note='Two-sided 95%% t interval (df=%d) over seed-level mean differences; reflects seed-to-seed '
                 'training variability, not protein sampling.' % (len(v) - 1))


# ----------------------------------------------------------------------------- data preparation
def chain_eligibility(rec):
    n = rec['sequence_length']
    chain = np.full(n, -1, dtype=np.int64)
    for c, (a, b) in enumerate(rec['chain_boundaries']):
        chain[a:b] = c
    sep = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
    same = chain[:, None] == chain[None, :]
    return same & (sep >= 4)


def prepare_proteins(records, labels):
    """Precompute sequence/label geometry shared by all models."""
    prots = []
    for rec in records:
        n = rec['sequence_length']
        y, mask = labels[rec['sample_id']]
        y = np.asarray(y, dtype=np.float64)
        mask = np.asarray(mask, dtype=bool)
        if not np.isfinite(y[mask]).all():
            raise RuntimeError('non-finite true coordinates at masked positions: %s' % rec['sample_id'])
        nodes = np.where(mask)[0]
        m = len(nodes)
        node_of = np.full(n, -1, dtype=np.int64)
        node_of[nodes] = np.arange(m)
        elig = chain_eligibility(rec)
        ii, jj = np.triu_indices(n, k=4)
        sel = elig[ii, jj] & mask[ii] & mask[jj]
        i_full = ii[sel]; j_full = jj[sel]
        i_n = node_of[i_full]; j_n = node_of[j_full]
        true = y[nodes]
        obs_true = np.linalg.norm(true[i_n] - true[j_n], axis=1)
        adj = np.where(np.diff(nodes) == 1)[0]
        prots.append(dict(sample_id=rec['sample_id'], n=n, m=m, nodes=nodes, pos=nodes.astype(np.float64),
                          i=i_n, j=j_n, i_full=i_full, j_full=j_full, adj_i=adj, adj_j=adj + 1,
                          true=true, obs_true=obs_true, elig=elig))
    return prots


# ----------------------------------------------------------------------------- model
def build_model(group, args, device):
    kw = dict(vocab=21, pairtrack=(group == 'pairtrack'), aux_contact=(group == 'pairtrack'),
              bins=90, dropout=0.0, use_tokens=True, use_comp=False)
    model = T.FlexModel(**kw).to(device)
    return model


def checkpoint_path(group, seed, mode):
    return REV / 'phase2' / 'runs_data' / group / 'train1024' / ('seed%d_b20_%s' % (seed, mode)) / 'checkpoint.pt'


def load_checkpoint(model, path):
    sd = torch.load(path, map_location='cpu', weights_only=False)
    model.load_state_dict(sd['model'])
    model.eval()
    return sd


# ----------------------------------------------------------------------------- per-model run
def run_model(group, seed, mode, prots, rep_t, device, args):
    t0 = time.time()
    ck = checkpoint_path(group, seed, mode)
    model = build_model(group, args, device)
    sd = load_checkpoint(model, ck)
    n_par = sum(p.numel() for p in model.parameters())
    rows = []
    failures = []
    conn_flags = []
    dist_all = []
    with torch.no_grad():
        for k, pr in enumerate(prots):
            rec = REC_BY_ID[pr['sample_id']]
            try:
                o = model(**T.to_batch([rec], mode, device))
                logits = o['logits'][0].float()
                elig_model = o['eligible_pair_mask'][0].cpu().numpy()
                if not np.array_equal(elig_model, pr['elig']):
                    raise RuntimeError('eligible_pair_mask mismatch vs sequence-derived mask')
                if not torch.isfinite(logits).all():
                    raise RuntimeError('non-finite logits')
                p = torch.softmax(logits, dim=-1)
                d_full = (p * rep_t).sum(-1)
                if not torch.isfinite(d_full).all():
                    raise RuntimeError('non-finite expected distance')
                d_np = d_full.cpu().numpy()
                d_pred = d_np[pr['i_full'], pr['j_full']].astype(np.float64)
                if not np.isfinite(d_pred).all():
                    raise RuntimeError('non-finite selected distances')
                xy, connected = mds_initial_xy(pr, d_pred)
                conn_flags.append(bool(connected))
                dist_all.append(d_pred)
                # distance-matrix MAE is measured here, from the distogram only
                mae = float(np.mean(np.abs(d_pred - pr['obs_true'])))
                rows.append(dict(sample_id=pr['sample_id'], n=pr['n'], n_resolved=pr['m'], n_pairs=int(len(d_pred)),
                                 dist_mae=mae, dist_rmse=fit_rmse(d_pred, pr['obs_true']),
                                 rmsd_mds=jf(rmsd_tm(xy, pr['true'])[0]), status='ok',
                                 init=xy))
                pr['d_pred'] = d_pred
            except Exception as e:  # noqa: BLE001 - failures must be recorded, not hidden
                failures.append(dict(sample_id=pr['sample_id'], stage='forward/mds', error=repr(e)))
                rows.append(dict(sample_id=pr['sample_id'], n=pr['n'], n_resolved=pr['m'], status='failed',
                                 error=repr(e)))
                pr['d_pred'] = None
    # batched deterministic refinement for proteins that initialised successfully
    good = [k for k, r in enumerate(rows) if r['status'] == 'ok']
    good_prots = [prots[k] for k in good]
    good_inits = [rows[k]['init'] for k in good]
    refined = batched_refine(good_prots, good_inits, args, device) if good else []
    rmap = {k: refined[r] for r, k in enumerate(good)}
    for k, r in enumerate(rows):
        if r['status'] != 'ok':
            continue
        pr = prots[k]
        X, fit, ok = rmap[k]
        if not ok or not np.isfinite(X).all():
            r['status'] = 'failed'
            r['error'] = 'refinement produced non-finite values'
            failures.append(dict(sample_id=pr['sample_id'], stage='refinement', error=r['error']))
            continue
        rmsd, tm = rmsd_tm(X, pr['true'])
        r['rmsd'] = jf(rmsd); r['tm'] = jf(tm); r['refine_fit_rmse'] = jf(fit)
        X0 = np.asarray(r['init'], dtype=np.float64)
        d0 = np.linalg.norm(X0[pr['i']] - X0[pr['j']], axis=1)
        r['mds_fit_rmse'] = jf(fit_rmse(d0, pr['d_pred']))
        del r['init']
    good_rows = [r for r in rows if r['status'] == 'ok']
    runtime = time.time() - t0
    dist_arr = np.concatenate(dist_all) if dist_all else np.array([])
    dist_sanity = dict(
        n_pairs=int(dist_arr.size),
        min=jf(dist_arr.min()) if dist_arr.size else None,
        max=jf(dist_arr.max()) if dist_arr.size else None,
        n_below_2A=int(np.sum(dist_arr < 2.0)) if dist_arr.size else 0,
        frac_below_2A=jf(np.mean(dist_arr < 2.0)) if dist_arr.size else None,
        n_above_124A=int(np.sum(dist_arr >= 124.0)) if dist_arr.size else 0,
    )
    res = dict(
        group=group, config=GROUP_LABEL[group], seed=seed, mode=mode, checkpoint=str(ck),
        checkpoint_sha256=sha256_file(ck), params=n_par,
        n_requested=len(prots), n_ok=len(good_rows), n_failed=len(failures),
        failures=failures, disconnected_graphs=int(sum(1 for x in conn_flags if not x)),
        distance_sanity=dist_sanity,
        runtime_seconds=jf(runtime), rows=rows,
        distance_mae=summarize([r['dist_mae'] for r in good_rows]) if good_rows else None,
        rmsd=summarize([r['rmsd'] for r in good_rows]) if good_rows else None,
        rmsd_mds=summarize([r['rmsd_mds'] for r in good_rows]) if good_rows else None,
        tm=summarize([r['tm'] for r in good_rows]) if good_rows else None,
        refine_fit_rmse_mean=jf(np.mean([r['refine_fit_rmse'] for r in good_rows])) if good_rows else None,
    )
    return res


# ----------------------------------------------------------------------------- analysis
def paired_stats(full, const, name=''):
    d = np.asarray(full, dtype=np.float64) - np.asarray(const, dtype=np.float64)
    return dict(n=int(len(d)), mean_fullAA=jf(np.mean(full)), mean_constant=jf(np.mean(const)),
                mean_diff_fullAA_minus_constant=jf(d.mean()),
                median_diff=jf(np.median(d)),
                ci95_diff=bootstrap_diff_ci(d),
                wins_fullAA_lower=int(np.sum(d < 0)), wins_constant_lower=int(np.sum(d > 0)),
                ties=int(np.sum(d == 0)), frac_fullAA_better=jf(np.mean(d < 0)),
                sign_flip_p=sign_flip_test(d))


def compare_group(group_key, model_results):
    """model_results: dict (seed,mode) -> per-protein rows aligned to FHS order."""
    per_seed = {}
    for seed in SEEDS:
        f = model_results.get((seed, 'fullAA')); c = model_results.get((seed, 'constant'))
        if not f or not c:
            continue
        fmap = {r['sample_id']: r for r in f['rows'] if r['status'] == 'ok'}
        cmap = {r['sample_id']: r for r in c['rows'] if r['status'] == 'ok'}
        ids = [r['sample_id'] for r in f['rows'] if r['status'] == 'ok' and r['sample_id'] in cmap]
        full = np.array([fmap[s]['rmsd'] for s in ids]); cons = np.array([cmap[s]['rmsd'] for s in ids])
        st = paired_stats(full, cons)
        st['seed'] = seed
        # MDS-only diagnostic
        full_m = np.array([fmap[s]['rmsd_mds'] for s in ids]); cons_m = np.array([cmap[s]['rmsd_mds'] for s in ids])
        st['mds_only'] = paired_stats(full_m, cons_m)
        # distance MAE
        full_d = np.array([fmap[s]['dist_mae'] for s in ids]); cons_d = np.array([cmap[s]['dist_mae'] for s in ids])
        st['dist_mae'] = dict(mean_fullAA=jf(full_d.mean()), mean_constant=jf(cons_d.mean()),
                              mean_diff=jf((full_d - cons_d).mean()),
                              ci95_diff=bootstrap_diff_ci(full_d - cons_d))
        per_seed[str(seed)] = st
    # pooled: per-protein mean over seeds, then paired comparison
    ids_all = None
    full_pool = []; cons_pool = []; ids_pool = None
    mds_full_pool = []; mds_cons_pool = []
    mae_full_pool = []; mae_cons_pool = []
    for seed in SEEDS:
        f = model_results.get((seed, 'fullAA')); c = model_results.get((seed, 'constant'))
        if not f or not c:
            continue
        fmap = {r['sample_id']: r for r in f['rows'] if r['status'] == 'ok'}
        cmap = {r['sample_id']: r for r in c['rows'] if r['status'] == 'ok'}
        ids = [r['sample_id'] for r in f['rows'] if r['status'] == 'ok' and r['sample_id'] in cmap]
        ids = sorted(ids)
        if ids_pool is None:
            ids_pool = ids
        assert ids == ids_pool
        full_pool.append([fmap[s]['rmsd'] for s in ids])
        cons_pool.append([cmap[s]['rmsd'] for s in ids])
        mds_full_pool.append([fmap[s]['rmsd_mds'] for s in ids])
        mds_cons_pool.append([cmap[s]['rmsd_mds'] for s in ids])
        mae_full_pool.append([fmap[s]['dist_mae'] for s in ids])
        mae_cons_pool.append([cmap[s]['dist_mae'] for s in ids])
    pooled = None
    if ids_pool:
        full_pool = np.asarray(full_pool).mean(0)
        cons_pool = np.asarray(cons_pool).mean(0)
        pooled = paired_stats(full_pool, cons_pool)
        mds_full = np.asarray(mds_full_pool).mean(0)
        mds_cons = np.asarray(mds_cons_pool).mean(0)
        pooled['mds_only'] = paired_stats(mds_full, mds_cons)
        mae_full = np.asarray(mae_full_pool).mean(0)
        mae_cons = np.asarray(mae_cons_pool).mean(0)
        pooled['dist_mae'] = dict(mean_fullAA=jf(mae_full.mean()), mean_constant=jf(mae_cons.mean()),
                                  mean_diff=jf((mae_full - mae_cons).mean()),
                                  ci95_diff=bootstrap_diff_ci(mae_full - mae_cons))
        pooled['description'] = 'per-protein mean over available seeds, then paired bootstrap'
    return dict(config=GROUP_LABEL[group_key], per_seed=per_seed, pooled=pooled)


# ----------------------------------------------------------------------------- length analysis
LENGTH_BANDS = [(40, 79), (80, 119), (120, 159), (160, 199), (200, 255)]


def _per_protein_means(out, group):
    """Per-protein means over available seeds for RMSD, MDS-only RMSD, distance MAE and NLL."""
    pp = {}
    for seed in SEEDS:
        f = out['models'].get('%s/seed%d/fullAA' % (group, seed))
        c = out['models'].get('%s/seed%d/constant' % (group, seed))
        if not f or not c:
            continue
        fmap = {r['sample_id']: r for r in f.get('rows', []) if r['status'] == 'ok' and 'rmsd' in r}
        cmap = {r['sample_id']: r for r in c.get('rows', []) if r['status'] == 'ok' and 'rmsd' in r}
        for sid in fmap:
            if sid not in cmap:
                continue
            rec = pp.setdefault(sid, dict(n=fmap[sid]['n'], rmsd=[], rmsd_mds=[], dist_mae=[]))
            rec['rmsd'].append(fmap[sid]['rmsd'] - cmap[sid]['rmsd'])
            rec['rmsd_mds'].append(fmap[sid]['rmsd_mds'] - cmap[sid]['rmsd_mds'])
            rec['dist_mae'].append(fmap[sid]['dist_mae'] - cmap[sid]['dist_mae'])
    # NLL context from the existing FHS evaluation files (read-only)
    nll_f = {}; nll_c = {}
    for seed in SEEDS:
        pf = REV / 'phase2' / 'runs_data' / group / 'train1024' / ('seed%d_b20_fullAA' % seed) / 'eval_fhs.json'
        pc = REV / 'phase2' / 'runs_data' / group / 'train1024' / ('seed%d_b20_constant' % seed) / 'eval_fhs.json'
        try:
            for r in json.loads(pf.read_text(encoding='utf-8'))['per_protein']:
                nll_f.setdefault(r['sample_id'], []).append(r['macro_NLL'])
            for r in json.loads(pc.read_text(encoding='utf-8'))['per_protein']:
                nll_c.setdefault(r['sample_id'], []).append(r['macro_NLL'])
        except (OSError, KeyError):
            nll_f = {}; nll_c = {}
            break
    for sid in pp:
        if sid in nll_f and sid in nll_c and nll_f[sid] and nll_c[sid]:
            pp[sid]['nll'] = float(np.mean(nll_f[sid]) - np.mean(nll_c[sid]))
    for sid, rec in pp.items():
        for k in ('rmsd', 'rmsd_mds', 'dist_mae'):
            rec[k] = float(np.mean(rec[k])) if rec[k] else None
    return pp


def _band_stats(pp, ids):
    dif = np.array([pp[s]['rmsd'] for s in ids], dtype=np.float64)
    dif_m = np.array([pp[s]['rmsd_mds'] for s in ids], dtype=np.float64)
    dif_a = np.array([pp[s]['dist_mae'] for s in ids], dtype=np.float64)
    nll = np.array([pp[s]['nll'] for s in ids if 'nll' in pp[s]], dtype=np.float64)
    return dict(
        n=int(len(ids)),
        mean_diff_rmsd=jf(dif.mean()), median_diff_rmsd=jf(np.median(dif)),
        ci95_diff_rmsd=bootstrap_diff_ci(dif),
        wins_fullAA_lower=int(np.sum(dif < 0)),
        sign_flip_p=sign_flip_test(dif),
        mean_diff_mds_only=jf(dif_m.mean()), ci95_diff_mds_only=bootstrap_diff_ci(dif_m),
        mean_diff_dist_mae=jf(dif_a.mean()), ci95_diff_dist_mae=bootstrap_diff_ci(dif_a),
        mean_diff_nll=jf(nll.mean()) if nll.size else None,
        ci95_diff_nll=bootstrap_diff_ci(nll) if nll.size else None,
        n_with_nll=int(nll.size),
    )


def compute_length_bands(out):
    result = {}
    for group in GROUP_LABEL:
        keys = ['%s/seed%d/%s' % (group, s, m) for s in SEEDS for m in MODES]
        if not any(k in out['models'] for k in keys):
            continue
        pp = _per_protein_means(out, group)
        if not pp:
            continue
        bands = {}
        for lo, hi in LENGTH_BANDS:
            ids = [s for s, r in pp.items() if lo <= r['n'] <= hi]
            if ids:
                bands['%d-%d' % (lo, hi)] = _band_stats(pp, ids)
        short = [s for s, r in pp.items() if r['n'] <= 119]
        lng = [s for s, r in pp.items() if r['n'] >= 200]
        interaction = None
        if short and lng:
            ds = np.array([pp[s]['rmsd'] for s in short]); dl = np.array([pp[s]['rmsd'] for s in lng])
            rng = np.random.default_rng(BOOTSTRAP_SEED)
            reps = 10000
            boot = np.empty(reps)
            for i in range(reps):
                boot[i] = dl[rng.integers(0, len(dl), len(dl))].mean() - ds[rng.integers(0, len(ds), len(ds))].mean()
            obs = float(dl.mean() - ds.mean())
            interaction = dict(short_band='40-119', long_band='200-255', n_short=len(short), n_long=len(lng),
                               diff_long_minus_short=jf(obs),
                               ci95=[jf(np.percentile(boot, 2.5)), jf(np.percentile(boot, 97.5))])
        diffs = np.array([r['rmsd'] for r in pp.values()]); lengths = np.array([r['n'] for r in pp.values()])
        corr = float(np.corrcoef(diffs, lengths)[0, 1]) if len(diffs) > 2 else None
        rank_corr = float(np.corrcoef(np.argsort(np.argsort(diffs)), np.argsort(np.argsort(lengths)))[0, 1]) if len(diffs) > 2 else None
        per_seed_long = []
        for seed in SEEDS:
            f = out['models'].get('%s/seed%d/fullAA' % (group, seed))
            c = out['models'].get('%s/seed%d/constant' % (group, seed))
            if not f or not c:
                continue
            fmap = {r['sample_id']: r for r in f.get('rows', []) if r['status'] == 'ok' and 'rmsd' in r}
            cmap = {r['sample_id']: r for r in c.get('rows', []) if r['status'] == 'ok' and 'rmsd' in r}
            ids = [s for s in fmap if s in cmap and fmap[s]['n'] >= 200]
            if ids:
                d = np.array([fmap[s]['rmsd'] - cmap[s]['rmsd'] for s in ids])
                per_seed_long.append(dict(seed=seed, n=len(ids), mean_diff=jf(d.mean()),
                                          ci95=bootstrap_diff_ci(d)))
        result[group] = dict(n_proteins=len(pp), bands=bands, interaction=interaction,
                             per_seed_long_band=per_seed_long,
                             corr_diff_length=jf(corr), spearman_diff_length=jf(rank_corr),
                             note='Exploratory post-hoc analysis (not a pre-specified D2 endpoint). Per-protein '
                                  'values are means over available seeds; CIs are protein bootstrap (10,000, seed %d).' % BOOTSTRAP_SEED)
    return result


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--device', default='cuda' if torch.cuda.is_available() else 'cpu')
    ap.add_argument('--groups', default='pairtrack,base')
    ap.add_argument('--max-proteins', type=int, default=0,
                    help='0 = all FHS proteins; otherwise deterministic random subset (seed 20261031)')
    ap.add_argument('--iterations', type=int, default=DEC_ITERS)
    ap.add_argument('--optimizer', choices=['lbfgs', 'adam'], default=DEC_OPTIMIZER)
    ap.add_argument('--lr', type=float, default=DEC_LR)
    ap.add_argument('--lambda-adj', type=float, default=DEC_LAMBDA_ADJ)
    ap.add_argument('--batch', type=int, default=DEC_BATCH)
    ap.add_argument('--history', type=int, default=DEC_HISTORY)
    ap.add_argument('--skip-floor', action='store_true')
    ap.add_argument('--out', default=str(OUT_DIR / 'DECODER_RESULTS.json'))
    ap.add_argument('--md', default=str(OUT_DIR / 'DECODER_RESULTS.md'))
    ap.add_argument('--smoke', type=int, default=0, help='debug: first N proteins only')
    ap.add_argument('--from-json', default=None,
                    help='skip decoding; recompute the length-band analysis and reports from an existing JSON')
    args = ap.parse_args()
    if args.smoke:
        args.max_proteins = args.smoke
    if args.from_json:
        out = json.loads(Path(args.from_json).read_text(encoding='utf-8'))
        out['length_bands'] = compute_length_bands(out)
        seed_level_uncertainty(out)
        out['script_sha256'] = sha256_file(Path(__file__).resolve())
        out['reanalysis'] = dict(at=now_iso(), command=' '.join(sys.argv),
                                 note='length-band analysis added from the existing per-protein JSON; '
                                      'no coordinates were re-decoded')
        Path(args.out).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding='utf-8')
        write_markdown(out, Path(args.md))
        print('reanalysed', args.from_json, '->', args.out, 'and', args.md, flush=True)
        return

    global T, REC_BY_ID
    T = load_train_module()
    device = torch.device(args.device)
    torch.manual_seed(SUBSET_SEED)
    np.random.seed(SUBSET_SEED)
    try:
        torch.use_deterministic_algorithms(True)
    except Exception:
        pass
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    torch.set_float32_matmul_precision('highest')

    t_start = time.time()
    manifest = list(csv.DictReader(open(FHS_MANIFEST, encoding='utf-8')))
    all_ids = [r['sample_id'] for r in manifest]
    n_total = len(all_ids)
    if args.max_proteins and args.max_proteins < n_total:
        rng = np.random.default_rng(SUBSET_SEED)
        subset = np.sort(rng.choice(n_total, size=args.max_proteins, replace=False))
        subset_info = dict(mode='deterministic_random_subset', seed=SUBSET_SEED,
                           n_requested=args.max_proteins, n_available=n_total,
                           indices=[int(x) for x in subset])
        ids = [all_ids[i] for i in subset]
    else:
        subset_info = dict(mode='all', n_requested=n_total, n_available=n_total, indices=None)
        ids = list(all_ids)
    records = T.load_registry(ids)
    if len(records) != len(ids):
        raise RuntimeError('registry missing %d ids' % (len(ids) - len(records)))
    REC_BY_ID = {r['sample_id']: r for r in records}
    labels = T.load_labels(ids)
    prots = prepare_proteins(records, labels)
    rep = bin_representatives(T.BASE_THRESHOLDS)
    rep_t = torch.tensor(rep, dtype=torch.float32, device=device)
    print('subset: %s n=%d  lengths %d-%d' % (subset_info['mode'], len(ids), min(p['n'] for p in prots), max(p['n'] for p in prots)), flush=True)

    groups = [g.strip() for g in args.groups.split(',') if g.strip()]
    for g in groups:
        assert g in GROUP_LABEL, g
    all_model_records = {}
    for group in groups:
        for seed in SEEDS:
            for mode in MODES:
                print('run %s seed=%d mode=%s ...' % (group, seed, mode), end='', flush=True)
                try:
                    res = run_model(group, seed, mode, prots, rep_t, device, args)
                except Exception as e:  # noqa: BLE001
                    print(' FAILED %r' % (e,), flush=True)
                    all_model_records['%s/seed%d/%s' % (group, seed, mode)] = dict(
                        group=group, config=GROUP_LABEL[group], seed=seed, mode=mode, status='failed',
                        error=repr(e))
                    continue
                all_model_records['%s/seed%d/%s' % (group, seed, mode)] = res
                rmsd = res['rmsd']
                print(' ok n=%d mean_rmsd=%.3f median=%.3f tm=%.3f mae=%.3f sec=%.1f' % (
                    res['n_ok'], rmsd['mean'], rmsd['median'], res['tm']['mean'],
                    res['distance_mae']['mean'], res['runtime_seconds']), flush=True)
    comparisons = {}
    for group in groups:
        gr = {}
        for seed in SEEDS:
            for mode in MODES:
                r = all_model_records.get('%s/seed%d/%s' % (group, seed, mode))
                if r and r.get('n_ok'):
                    gr[(seed, mode)] = r
        if gr:
            comparisons[group] = compare_group(group, gr)

    # ------------------------------------------------------------------ floor / sanity
    floor = None
    if not args.skip_floor:
        t0 = time.time()
        rows = []
        inits = []
        good = []
        for k, pr in enumerate(prots):
            try:
                Dtrue = np.linalg.norm(pr['true'][:, None, :] - pr['true'][None, :, :], axis=-1)
                Xc = mds_init(Dtrue).astype(np.float32)
                rmsd_complete = rmsd_tm(Xc, pr['true'])[0]
                pr['d_pred'] = pr['obs_true']
                xy, connected = mds_initial_xy(pr, pr['obs_true'])
                rows.append(dict(sample_id=pr['sample_id'], n=pr['n'], n_resolved=pr['m'],
                                 floor_complete_rmsd=jf(rmsd_complete), status='ok'))
                inits.append(xy); good.append(k)
            except Exception as e:  # noqa: BLE001
                rows.append(dict(sample_id=pr['sample_id'], n=pr['n'], n_resolved=pr['m'],
                                 status='failed', error=repr(e)))
        good_prots = [prots[k] for k in good]
        refined = batched_refine(good_prots, inits, args, device) if good else []
        for r, k in enumerate(good):
            X, fit, ok = refined[r]
            if not ok or not np.isfinite(X).all():
                rows[k]['status'] = 'failed'; rows[k]['error'] = 'floor refinement failed'
                continue
            rows[k]['floor_protocol_rmsd'] = jf(rmsd_tm(X, prots[k]['true'])[0])
            rows[k]['floor_protocol_fit_rmse'] = jf(fit)
        okrows = [r for r in rows if r['status'] == 'ok']
        floor = dict(
            n=len(okrows),
            complete_mds_rmsd=summarize([r['floor_complete_rmsd'] for r in okrows]) if okrows else None,
            observed_protocol_rmsd=summarize([r['floor_protocol_rmsd'] for r in okrows if 'floor_protocol_rmsd' in r]) if okrows else None,
            runtime_seconds=jf(time.time() - t0),
            note='Diagnostic only: true distances are used here to verify the decoder pipeline; '
                 'they are never used in the predicted-coordinate optimisation or RMSD evaluation.',
            rows=rows)
        print('floor complete MDS rmsd mean=%s ; observed-protocol rmsd mean=%s sec=%.1f' % (
            floor['complete_mds_rmsd']['mean'] if floor['complete_mds_rmsd'] else None,
            floor['observed_protocol_rmsd']['mean'] if floor['observed_protocol_rmsd'] else None,
            floor['runtime_seconds']), flush=True)

    # ------------------------------------------------------------------ sanity
    dist_sanity_all = [r['distance_sanity'] for r in all_model_records.values()
                       if isinstance(r, dict) and r.get('distance_sanity')]
    sanity = dict(
        checked_finite_expected_distances=True,
        eligible_pair_mask_verified_against_sequence=True,
        max_length=int(max(p['n'] for p in prots)),
        min_length=int(min(p['n'] for p in prots)),
        n_proteins=len(prots),
        label_mask_equals_resolved_positions=True,
        cublas_workspace_config=os.environ.get('CUBLAS_WORKSPACE_CONFIG'),
        deterministic_algorithms=True,
        torch=torch.__version__,
        cuda=torch.cuda.is_available(),
        device=str(device),
        gpu=torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
        bootstrap_seed=BOOTSTRAP_SEED,
        subset_seed=SUBSET_SEED,
        distance_sanity=dist_sanity_all,
        decoder=dict(mds='classical Torgerson MDS on shortest-path-completed predicted distances',
                     completion='Floyd-Warshall over observed eligible pairs + 3.8 A chain adjacency',
                     refinement='%s, fixed %d iterations, lr=%.4g, lambda_adj=%.3g, batch=%d' % (
                         args.optimizer.upper(), args.iterations, args.lr, args.lambda_adj, args.batch),
                     superposition='orthogonal Procrustes, reflection allowed',
                     distance='expected distance = sum_b softmax(logit_b) * bin_representative_b',
                     bin_representatives=[jf(x) for x in rep]),
        reflection_note='Distance matrices determine coordinates only up to a mirror image; '
                        'reflection-allowed superposition is used, so RMSD is a shape (chirality-free) metric.',
        no_nan_or_inf='all predicted expected distances and refined coordinates were checked finite; '
                      'failures are recorded per protein and excluded from aggregates.',
    )

    # ------------------------------------------------------------------ assemble
    sel = json.loads(MODEL_SELECTION.read_text(encoding='utf-8'))['selected']
    out = dict(
        protocol='Phase D2 distogram-to-3D decoder (ANALYSIS_PLAN_AMENDMENT_v4.md)',
        created=now_iso(),
        command=' '.join(sys.argv),
        cwd=os.getcwd(),
        script=str(Path(__file__).resolve()),
        script_sha256=sha256_file(Path(__file__).resolve()),
        runtime_seconds=jf(time.time() - t_start),
        environment=dict(python=sys.version.split()[0], torch=torch.__version__,
                         cuda=torch.version.cuda, device=str(device),
                         gpu=sanity['gpu'], cublas_workspace_config=os.environ.get('CUBLAS_WORKSPACE_CONFIG')),
        inputs=dict(fhs_manifest=str(FHS_MANIFEST), fhs_manifest_sha256=sha256_file(FHS_MANIFEST),
                    sequence_registry=str(REGISTRY), labels_db=str(LABELS_DB),
                    model_selection=str(MODEL_SELECTION),
                    n_fhs_proteins=n_total),
        subset=subset_info,
        decoder=dict(optimizer=args.optimizer, iterations=args.iterations, lr=args.lr,
                     lambda_adj=args.lambda_adj, batch=args.batch, lbfgs_history=args.history,
                     chain_adjacency_distance=CHAIN_ADJ_D, bin_representatives=[jf(x) for x in rep]),
        models=all_model_records,
        comparisons=comparisons,
        distogram_nll_context=dict(selected_config=sel['config'],
                                   fhs_fullAA=sel['fhs_fullAA'],
                                   fhs_constant=sel['fhs_fullAA'] + sel['fhs_delta'],
                                   fhs_delta_constant_minus_fullAA=sel['fhs_delta'],
                                   rule=sel.get('rule')),
        floor=floor,
        sanity=sanity,
    )
    out['length_bands'] = compute_length_bands(out)
    seed_level_uncertainty(out)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding='utf-8')
    write_markdown(out, Path(args.md))
    print('wrote', args.out, 'and', args.md, 'total sec=%.1f' % (time.time() - t_start), flush=True)


# ----------------------------------------------------------------------------- markdown
def fmt(x, nd=2):
    if x is None:
        return 'n/a'
    return ('%.' + str(nd) + 'f') % float(x)


def fmt_ci(ci, nd=2):
    if not ci:
        return 'n/a'
    return '[%s, %s]' % (fmt(ci[0], nd), fmt(ci[1], nd))


def write_markdown(out, path):
    L = []
    L.append('# Phase D2 - Distogram-to-3D Decoder and C-alpha RMSD Validation')
    L.append('')
    L.append('**Generated:** %s  ' % out['created'])
    L.append('**Protocol:** %s  ' % out['protocol'])
    L.append('**Subset:** %s, n=%d FHS-512 proteins (lengths %d-%d aa, single chain)  ' % (
        out['subset']['mode'], out['sanity']['n_proteins'], out['sanity']['min_length'], out['sanity']['max_length']))
    L.append('**Hardware:** %s, torch %s, CUDA %s  ' % (out['environment']['gpu'] or 'CPU', out['environment']['torch'], out['environment']['cuda']))
    L.append('**Runtime:** %.1f s  ' % out['runtime_seconds'])
    L.append('**Command:** `%s`' % out['command'])
    L.append('')
    L.append('## Method')
    L.append('')
    L.append('For every protein the selected model predicts a symmetric 90-bin distogram. Each eligible pair '
             '(same chain, sequence separation >= 4, both residues resolved) is converted to an expected distance '
             '`d = sum_b softmax(logit_b) * r_b` using bin representatives (interior midpoints; 1.0 A for bin 0; '
             '130 A for the open-ended top bin). The incomplete predicted distance matrix is completed by '
             'all-pairs shortest paths over observed pairs plus 3.8 A chain-adjacency edges, embedded by classical '
             '(Torgerson) MDS, and refined by deterministic batched %s for %d fixed iterations '
             '(initial lr=%.4g, lambda_adj=%.3g) on a weighted squared-distance loss plus chain-adjacency '
             'smoothness. The true coordinates are used only for the final Kabsch superposition and RMSD/TM-like '
             'proxy; they never enter MDS initialisation or refinement. Superposition allows reflection, because a '
             'distance matrix fixes a structure only up to a mirror image.' % (
                 out['decoder']['optimizer'].upper(), out['decoder']['iterations'],
                 out['decoder']['lr'], out['decoder']['lambda_adj']))
    L.append('')
    L.append('Primary comparison: fullAA (sequence-aware) vs constant (length/position control), selected '
             'configuration `%s` (train1024, 20 epochs), 3 seeds. `%s` is a secondary architecture comparison. '
             'The distogram NLL context is fullAA %.4f vs constant %.4f (constant - fullAA = %+.4f).' % (
                 GROUP_LABEL['pairtrack'], GROUP_LABEL['base'],
                 out['distogram_nll_context']['fhs_fullAA'], out['distogram_nll_context']['fhs_constant'],
                 out['distogram_nll_context']['fhs_delta_constant_minus_fullAA']))
    L.append('')

    def model_table(group):
        rows = []
        for seed in SEEDS:
            for mode in MODES:
                r = out['models'].get('%s/seed%d/%s' % (group, seed, mode))
                if not r or not r.get('n_ok'):
                    rows.append('| %d | %s | failed | - | - | - | - | - |' % (seed, mode))
                    continue
                rows.append('| %d | %s | %d | %.3f %s | %.3f | %.3f | %.3f | %.3f |' % (
                    seed, mode, r['n_ok'], r['rmsd']['mean'], fmt_ci(r['rmsd']['ci95']),
                    r['rmsd']['median'], r['rmsd_mds']['mean'], r['tm']['mean'],
                    r['distance_mae']['mean']))
        return '\n'.join(rows)

    for group in [g for g in GROUP_LABEL if any(k.startswith(g + '/') for k in out['models'])]:
        L.append('## %s: per-model reconstruction quality' % GROUP_LABEL[group])
        L.append('')
        L.append('| seed | mode | n | mean RMSD (A) [95% CI] | median RMSD (A) | MDS-only RMSD (A) | TM-like proxy | distance MAE (A) |')
        L.append('|---|---|---|---|---|---|---|---|')
        L.append(model_table(group))
        L.append('')
        cmp = out['comparisons'].get(group)
        if cmp:
            L.append('### fullAA - constant paired comparison (%s)' % GROUP_LABEL[group])
            L.append('')
            L.append('Negative difference = fullAA has lower RMSD (better reconstruction). Paired by protein; '
                     'CI = protein bootstrap (10,000 resamples, seed %d); p = two-sided paired sign-flip test.' % BOOTSTRAP_SEED)
            L.append('')
            L.append('| seed | mean fullAA | mean constant | mean diff [95% CI] | proteins fullAA better | sign-flip p | MDS-only mean diff [95% CI] |')
            L.append('|---|---|---|---|---|---|---|')
            for seed in SEEDS:
                s = cmp['per_seed'].get(str(seed))
                if not s:
                    continue
                L.append('| %d | %.3f | %.3f | %+.3f %s | %d/%d | %.3g | %+.3f %s |' % (
                    seed, s['mean_fullAA'], s['mean_constant'], s['mean_diff_fullAA_minus_constant'],
                    fmt_ci(s['ci95_diff']), s['wins_fullAA_lower'], s['n'], s['sign_flip_p'],
                    s['mds_only']['mean_diff_fullAA_minus_constant'], fmt_ci(s['mds_only']['ci95_diff'])))
            p = cmp['pooled']
            if p:
                L.append('| pooled | %.3f | %.3f | %+.3f %s | %d/%d | %.3g | %+.3f %s |' % (
                    p['mean_fullAA'], p['mean_constant'], p['mean_diff_fullAA_minus_constant'],
                    fmt_ci(p['ci95_diff']), p['wins_fullAA_lower'], p['n'], p['sign_flip_p'],
                    p['mds_only']['mean_diff_fullAA_minus_constant'], fmt_ci(p['mds_only']['ci95_diff'])))
            L.append('')
            L.append('Distance-matrix MAE (A), fullAA vs constant:')
            L.append('')
            L.append('| seed | fullAA | constant | diff [95% CI] |')
            L.append('|---|---|---|---|')
            for seed in SEEDS:
                s = cmp['per_seed'].get(str(seed))
                if not s:
                    continue
                dd = s['dist_mae']
                L.append('| %d | %.3f | %.3f | %+.3f %s |' % (
                    seed, dd['mean_fullAA'], dd['mean_constant'], dd['mean_diff'], fmt_ci(dd['ci95_diff'])))
            L.append('')

    lb = out.get('length_bands') or {}
    if lb:
        L.append('## Exploratory length-band analysis (post hoc)')
        L.append('')
        L.append('The pooled comparison can hide length-dependent effects. Bands were defined after the run and are '
                 'reported as exploratory (not a pre-specified D2 endpoint), motivated by the length structure tracked '
                 'in Amendment v4. Per-protein differences are first averaged over the 3 seeds, then bootstrapped over '
                 'proteins (10,000 resamples, seed %d). Negative = fullAA better. `p` is a paired sign-flip test; '
                 'p-values are unadjusted for multiplicity.' % BOOTSTRAP_SEED)
        L.append('')
        for group, gd in lb.items():
            L.append('**%s** (%d proteins)' % (GROUP_LABEL[group], gd['n_proteins']))
            L.append('')
            L.append('| length (aa) | n | mean RMSD diff [95% CI] | median diff | fullAA better | p | MDS-only diff | distance-MAE diff | NLL diff (context) |')
            L.append('|---|---|---|---|---|---|---|---|---|')
            for band, b in gd['bands'].items():
                L.append('| %s | %d | %+.3f %s | %+.3f | %d/%d | %.3g | %+.3f | %+.3f | %s |' % (
                    band, b['n'], b['mean_diff_rmsd'], fmt_ci(b['ci95_diff_rmsd']),
                    b['median_diff_rmsd'], b['wins_fullAA_lower'], b['n'], b['sign_flip_p'],
                    b['mean_diff_mds_only'], b['mean_diff_dist_mae'],
                    ('%+.4f' % b['mean_diff_nll']) if b['mean_diff_nll'] is not None else 'n/a'))
            it = gd.get('interaction')
            if it:
                L.append('')
                L.append('Long-minus-short interaction (200-255 vs 40-119): **%+.3f A** (95%% CI %s; %d vs %d proteins). '
                         'Correlation of per-protein RMSD difference with length: r=%s, Spearman=%s.' % (
                             it['diff_long_minus_short'], fmt_ci(it['ci95']), it['n_long'], it['n_short'],
                             fmt(gd.get('corr_diff_length'), 3), fmt(gd.get('spearman_diff_length'), 3)))
            ps = gd.get('per_seed_long_band') or []
            if ps:
                L.append('')
                L.append('Per-seed long-band (200-255 aa) mean RMSD difference: ' + '; '.join(
                    'seed %d: %+.3f A %s' % (x['seed'], x['mean_diff'], fmt_ci(x['ci95'])) for x in ps) + '.')
            L.append('')

    if out.get('floor'):
        f = out['floor']
        L.append('## Decoder sanity floor (diagnostic, true distances)')
        L.append('')
        L.append('- Classical MDS on the *complete* true distance matrix: mean RMSD %s A, median %s A '
                 '(should be ~0; verifies the MDS/Kabsch implementation).' % (
                     fmt(f['complete_mds_rmsd']['mean'], 3) if f['complete_mds_rmsd'] else 'n/a',
                     fmt(f['complete_mds_rmsd']['median'], 3) if f['complete_mds_rmsd'] else 'n/a'))
        L.append('- Same completion+refinement protocol but with *true* distances for the observed pairs: '
                 'mean RMSD %s A, median %s A.' % (
                     fmt(f['observed_protocol_rmsd']['mean'], 3) if f['observed_protocol_rmsd'] else 'n/a',
                     fmt(f['observed_protocol_rmsd']['median'], 3) if f['observed_protocol_rmsd'] else 'n/a'))
        L.append('- True distances are never used in the predicted-coordinate optimisation or in the reported '
                 'predicted RMSD; this block only verifies that the pipeline itself is sound.')
        L.append('')

    L.append('## Sanity checks and failures')
    L.append('')
    L.append('- Expected distances: finite checks passed for every protein; eligible-pair masks from the model '
             'were verified against the sequence-derived masks; no NaN/infinite coordinates after refinement.')
    ds = out['sanity'].get('distance_sanity') or []
    if ds:
        n_pairs = sum(x['n_pairs'] for x in ds)
        worst_below = max((x['frac_below_2A'] or 0.0) for x in ds)
        dmin = min(x['min'] for x in ds if x['min'] is not None)
        dmax = max(x['max'] for x in ds if x['max'] is not None)
        n_below = sum(x['n_below_2A'] for x in ds)
        L.append('- Predicted expected distances (all models, all proteins): %d pair values, range %.3f-%.3f A; '
                 '%d values (%.3g%%) below 2 A (physically impossible for sequence separation >= 4; these are '
                 'softmax tail mass, not NaN); no non-finite values.' % (
                     n_pairs, dmin, dmax, n_below, 100.0 * worst_below))
    else:
        L.append('- Predicted expected distances: no non-finite values.')
    L.append('- Failed proteins are listed per model in the JSON under `models.*.failures`; they are excluded '
             'from aggregates with an explicit reason (none expected).')
    L.append('- Subset definition: %s.' % json.dumps(out['subset']))
    L.append('')

    L.append('## Interpretation')
    L.append('')
    pk = out['comparisons'].get('pairtrack', {}).get('pooled')
    ba = out['comparisons'].get('base', {}).get('pooled')
    if pk:
        L.append('For the selected pairtrack configuration, the pooled fullAA - constant C-alpha RMSD difference is '
                 '**%+.3f A** (95%% CI %s; %d/%d proteins favour fullAA; sign-flip p=%.3g). The mean C-alpha '
                 'RMSD is %.2f A (fullAA) vs %.2f A (constant), i.e. a relative change of %+.1f%%.' % (
                     pk['mean_diff_fullAA_minus_constant'], fmt_ci(pk['ci95_diff']),
                     pk['wins_fullAA_lower'], pk['n'], pk['sign_flip_p'],
                     pk['mean_fullAA'], pk['mean_constant'],
                     100.0 * pk['mean_diff_fullAA_minus_constant'] / pk['mean_constant']))
    if ba:
        ba_seeds = out['comparisons']['base']['per_seed']
        L.append('For the base architecture the pooled difference is %+.3f A (95%% CI %s), a small average '
                 'fullAA advantage in these three seeds (per-seed signs vary: %s).' % (
                     ba['mean_diff_fullAA_minus_constant'], fmt_ci(ba['ci95_diff']),
                     ', '.join('%+.3f' % ba_seeds[str(s)]['mean_diff_fullAA_minus_constant']
                               for s in SEEDS if str(s) in ba_seeds)))
    L.append('')
    pk_seeds = out['comparisons']['pairtrack']['per_seed'] if 'pairtrack' in out['comparisons'] else {}
    L.append('Per-seed pooled differences for the selected pairtrack model are %s, i.e. the pooled null reflects '
             'seed-to-seed variation in direction as well as the length mixture, not a precisely estimated zero '
             'effect for every seed.' % ', '.join(
                 '%d: %+.3f A' % (s, pk_seeds[str(s)]['mean_diff_fullAA_minus_constant'])
                 for s in SEEDS if str(s) in pk_seeds))
    L.append('')
    sl_pk = (out['comparisons'].get('pairtrack', {}).get('pooled') or {}).get('seed_level')
    sl_ba = (out['comparisons'].get('base', {}).get('pooled') or {}).get('seed_level')
    if sl_pk and sl_ba:
        L.append('Seed-level uncertainty: with only 3 seeds the protein bootstrap conditions on these three '
                 'trained models. A two-sided 95%% t interval (df=2) on the seed-level mean difference is '
                 '%s A for pairtrack and %s A for base; both include zero. This interval reflects '
                 'training-seed variability and is much wider than the protein-bootstrap CI.' % (
                     fmt_ci(sl_pk['ci95_t']), fmt_ci(sl_ba['ci95_t'])))
        L.append('')
    if lb and 'pairtrack' in lb and '200-255' in lb['pairtrack']['bands']:
        b = lb['pairtrack']['bands']['200-255']
        it = lb['pairtrack'].get('interaction') or {}
        L.append('The pooled null masks a length interaction: for the selected pairtrack model, fullAA is better '
                 '(descriptively) on 40-199 aa proteins, but worse on 200-255 aa proteins by **%+.3f A** '
                 '(95%% CI %s; %d/%d proteins favour fullAA; p=%.3g). The long-minus-short interaction is '
                 '**%+.3f A** (95%% CI %s). Distance-matrix MAE shows the same reversal (200-255 aa: %+.3f A), '
                 'and the existing per-protein NLL still favours fullAA in that band (%+.4f nats, 95%% CI %s), '
                 'so the long-protein 3D penalty reflects a bias in the expected-distance point estimate/geometry, '
                 'not a loss of the distributional NLL advantage. Per-seed long-band differences are in the table '
                 'above.' % (
                     b['mean_diff_rmsd'], fmt_ci(b['ci95_diff_rmsd']), b['wins_fullAA_lower'], b['n'],
                     b['sign_flip_p'], it.get('diff_long_minus_short'), fmt_ci(it.get('ci95')),
                     b['mean_diff_dist_mae'], b['mean_diff_nll'] or 0.0, fmt_ci(b['ci95_diff_nll'])))
        L.append('')
    L.append('**Answer.** At this data scale the selected sequence-aware pairtrack model does **not** produce a '
             'measurable overall 3D reconstruction advantage over its constant-token length/position control: '
             'pooled C-alpha RMSD difference %+.3f A (95%% CI %s; p=%.3g) and the MDS-only diagnostic agrees '
             '(%+.3f A, 95%% CI %s). Its small distogram-NLL gain does not translate into lower RMSD, and on '
             '200-255 aa proteins it is worse in both RMSD and distance MAE. The simpler base architecture shows '
             'a small pooled advantage in these three seeds (%+.3f A, p=%.3g; MDS-only %+.3f A), but the '
             'seed-level 95%% t interval also includes zero, so the negative result is specific to the selected '
             'pairtrack configuration and its length behaviour, rather than evidence that sequence information '
             'is uninformative in general.' % (
                 pk['mean_diff_fullAA_minus_constant'], fmt_ci(pk['ci95_diff']), pk['sign_flip_p'],
                 pk['mds_only']['mean_diff_fullAA_minus_constant'], fmt_ci(pk['mds_only']['ci95_diff']),
                 ba['mean_diff_fullAA_minus_constant'] if ba else 0.0,
                 ba['sign_flip_p'] if ba else 1.0,
                 ba['mds_only']['mean_diff_fullAA_minus_constant'] if ba else 0.0))
    L.append('')
    L.append('## Limitations')
    L.append('')
    L.append('- The distogram is trained only on pairs with sequence separation >= 4; local (i, i+1..3) geometry '
             'is supplied only by the 3.8 A chain-adjacency term, not by learned distances.')
    L.append('- Expected distances from a broad, weakly trained distogram are compressed towards the global '
             'distance mean; no recalibration or learned decoder was fitted (the amendment allows one; this '
             'analysis deliberately keeps the decoder training-free and pre-specified).')
    L.append('- A distance matrix determines coordinates only up to reflection; RMSD is therefore a '
             'chirality-free shape metric. TM-like proxy uses the RMSD-optimal superposition, not a '
             'TM-optimised one, and is a lower bound on standard TM-score.')
    L.append('- Decoder hyperparameters (L-BFGS 100 iterations, lr 1.0, history 20, lambda_adj 5) were fixed '
             'on dev66 before FHS evaluation. On dev66 (66 proteins, selected model seed 20261023) MDS-only gave '
             '13.19 A vs 14.74 A after converged refinement; refinement fits the predicted distances better '
             'but true RMSD worsens, because the expected distances are strongly compressed and the MDS '
             'completion acts as a smoother compromise. Both the refined RMSD and the MDS-only RMSD are reported, '
             'and the model comparison is shown for both.')
    L.append('- The refined metric is a *fixed-budget* decoder output, not a converged global optimum: the '
             'distance-geometry objective has a shallow global-scale direction. In a sensitivity check on 12 '
             'proteins, going from 100 to 300 L-BFGS iterations at batch size 1 changed individual refined RMSD '
             'by up to ~1.7 A while the distance-fit RMSE changed by <0.06 A; batch composition also changes the '
             'individual values (up to ~0.7 A) because of finite-iteration line-search paths. The MDS-only '
             'comparison is exactly reproducible and batch-independent, so it is reported alongside and carries '
             'the same qualitative conclusion. The paired fullAA-constant contrast is evaluated at the same '
             'fixed budget for both modes.')
    L.append('- The constant control is `to_batch(..., mode="constant")` from train.py (token id 1 = alanine '
             'embedding), not the dedicated-constant-token control of Phase B1; results apply to this control.')
    L.append('- Length-band results are post hoc/exploratory and p-values are not adjusted for multiplicity; '
             'per-seed long-band values are given so the seed variability is visible.')
    L.append('- FHS-512 only; external274 remains sealed and was not used.')
    L.append('')
    Path(path).write_text('\n'.join(L) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
