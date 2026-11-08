# Phase D1: small pair head on frozen ESM-2 150M embeddings (true vs sequence-shuffled order control).
#
# Data / labels / masks / metrics / optimisation protocol mirror phase2/train/train.py:
#   * labels: read-only labels.sqlite, same validation (hash checks) as load_labels()
#   * masks: same eligible-pair definition (same chain, |i-j|>=4, both residues labelled)
#   * loss: 90 bins, thresholds from c15_model.THRESHOLDS, layer-equal mean over gaps 4-11/12-23/24+
#   * protocol: AdamW lr1e-3 wd1e-4 betas(.9,.999), effective batch 4 (micro 1), clip 1.0,
#     shuffle per epoch with random.Random(seed+epoch), deterministic where supported, 20/40 epochs.
#
# Head: Linear(640->128) projection; pair features [h_i+h_j, |h_i-h_j|, h_i*h_j] (3*128)
#       + 16-d separation embedding + same-chain indicator = 401-d -> MLP -> 256 -> 90 bins.
# ESM-2 is never fine-tuned; only the head is trained.
#
# New files only under phase2/esm_head/.
import sys, os, io, json, csv, time, math, random, hashlib, sqlite3, argparse, datetime
os.environ.setdefault('CUBLAS_WORKSPACE_CONFIG', ':4096:8')
from pathlib import Path
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F
sys.stdout.reconfigure(encoding='utf-8')

ROOT = Path(r'D:\protein_recovery_work')
REV = ROOT / 'peerj_revision_20261030'
A = ROOT / 'sequence_model_stageA_20261027_102225_966683'
DB = A / 'labels' / 'labels.sqlite'
S1 = ROOT / 'postC22_stage1_fhs512_heldout_20261030_184403'
REL = ROOT / 'postC22_stage2a_seeds2425_40ep_20261030_190604' / 'release_seed2425'
DATA = REV / 'phase2' / 'data'
EMB = REV / 'phase2' / 'esm150'
OUT_ROOT = REV / 'phase2' / 'esm_head'
sys.path.insert(0, str(REL / 'code'))
from c15_model import THRESHOLDS as BASE_THRESHOLDS
BASE_THRESHOLDS = tuple(BASE_THRESHOLDS)
assert len(BASE_THRESHOLDS) + 1 == 90, len(BASE_THRESHOLDS)
assert float(BASE_THRESHOLDS[12]) == 8.0, BASE_THRESHOLDS[12]   # first 13 bins == contact (<8 A)
BINS = 90
CONTACT_BINS = 13
SEP_MAX = 32
ACCUM = 4
QQ = 'SELECT sequence_length,seqres_indices,author_residue_ids,residue_letters,label_mask,coordinates,coordinates_sha256,mapping_sha256 FROM coordinates WHERE sample_id=?'
SEEDS = (20261023, 20261024, 20261025)
EMB_MODEL = 'facebook/esm2_t30_150M_UR50D'
EMB_DIM = 640


def log(*args):
    print(*args, flush=True)


def load_json(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))


def manifest_ids(path):
    p = Path(path)
    if p.suffix.lower() == '.csv':
        with p.open(encoding='utf-8', newline='') as f:
            return [r['sample_id'] for r in csv.DictReader(f)]
    return [x['sample_id'] for x in load_json(p)['samples']]


# ---------------- data (copied minimal validation from phase2/train/train.py) ----------------
_REG = None


def load_registry(ids):
    """Same registry loader / validation as train.py:load_registry (single chain partition)."""
    global _REG
    if _REG is None:
        _REG = {}
        with (A / 'SEQUENCE_REGISTRY.csv').open(encoding='utf-8-sig', newline='') as f:
            for row in csv.DictReader(f):
                _REG[row['sample_id']] = dict(
                    sample_id=row['sample_id'], amino_acid_sequence=row['amino_acid_sequence'],
                    sequence_length=int(row['sequence_length']),
                    chain_boundaries=json.loads(row['chain_boundaries']))
    missing = [s for s in ids if s not in _REG]
    assert not missing, ('registry missing', missing[:5])
    return [_REG[s] for s in ids]


def load_labels(ids):
    """Same read-only label validation as train.py:load_labels."""
    labels = {}
    conn = sqlite3.connect(DB.as_uri() + '?mode=ro&immutable=1', uri=True)
    try:
        for sid in ids:
            row = conn.execute(QQ, (sid,)).fetchone()
            assert row is not None, sid
            n, indices, authors, letters, mask, blob, coord_sha, mapping_sha = row
            indices = json.loads(indices); authors = json.loads(authors)
            assert len(blob) == 24 * len(indices) and hashlib.sha256(blob).hexdigest() == coord_sha
            canonical = json.dumps(dict(indices=indices, author_ids=authors, letters=letters),
                                   sort_keys=True, separators=(',', ':')).encode()
            assert hashlib.sha256(canonical).hexdigest() == mapping_sha and len(indices) >= 40
            obs = np.frombuffer(blob, dtype='<f8').reshape(-1, 3).astype(np.float64)
            assert np.isfinite(obs).all()
            tgt = np.full((n, 3), np.nan); tgt[indices] = obs
            labels[sid] = (tgt, np.array([x == '1' for x in mask], dtype=bool))
    finally:
        conn.close()
    return labels


def embeddings_path(split_name, cond):
    return EMB / ('emb_%s_%s.npz' % (split_name, cond))


def load_embeddings_gpu(split_name, cond, ids, byid, device):
    """Load frozen fp16 embeddings onto the GPU once; verify length/finite/dim (sanity checks)."""
    path = embeddings_path(split_name, cond)
    out = {}
    t0 = time.time()
    with np.load(path) as z:
        assert set(z.files) == set(ids), (path.name, len(z.files), len(ids))
        for sid in ids:
            a = z[sid]
            n = byid[sid]['sequence_length']
            assert a.dtype == np.float16, (sid, a.dtype)
            assert a.shape == (n, EMB_DIM), (sid, a.shape, n)
            assert np.isfinite(a).all(), ('non-finite embedding', sid)
            out[sid] = torch.from_numpy(a).to(device)
    log('loaded %s %s: %d proteins, %.1fs' % (path.name, tuple(next(iter(out.values())).shape), len(out), time.time() - t0))
    return out


# ---------------- masks / pair-label structures ----------------
def build_masks(rec):
    """Single-protein equivalent of train.py:sequence_masks_local (all positions valid)."""
    n = rec['sequence_length']
    bounds = rec['chain_boundaries']
    chains = np.full(n, -1, dtype=np.int64)
    end = 0
    for c, pair in enumerate(bounds):
        aa, zz = int(pair[0]), int(pair[1])
        assert aa == end and aa < zz <= n, ('CHAIN', rec['sample_id'], bounds)
        chains[aa:zz] = c
        end = zz
    assert end == n, ('CHAIN_END', rec['sample_id'])
    idx = np.arange(n, dtype=np.int64)
    sep = np.abs(idx[:, None] - idx[None, :])
    same = chains[:, None] == chains[None, :]
    elig = same & (sep >= 4)
    return dict(sep=np.minimum(sep, 255).astype(np.uint8),
                elig=elig, chains=chains,
                n_pairs=int(elig.sum()))


def build_protein(rec, lab, split, device, need_eval_arrays):
    """Pre-compute sep/eligible masks, frozen loss targets (bins) and per-layer pair index sets.

    Training loss only needs: flat indices of labelled eligible pairs, their distance bin, and the
    per-layer index subsets. Evaluation additionally needs numpy copies plus contact truth.
    """
    n = rec['sequence_length']
    assert n <= 256
    m = build_masks(rec)
    sep_np = m['sep']; elig_np = m['elig']; chains_np = m['chains']
    y, mask = lab
    coords = torch.from_numpy(y); mask_t = torch.from_numpy(mask)
    safe = torch.where(mask_t[:, None], coords, torch.zeros_like(coords))
    d = torch.linalg.vector_norm(safe[:, None, :] - safe[None, :, :], dim=-1).numpy()  # float64, same as train.py
    ii, jj = np.triu_indices(n, k=4)
    valid = elig_np[ii, jj] & mask[ii] & mask[jj]
    assert valid.any(), ('no valid pairs', rec['sample_id'])
    gap = (jj - ii)[valid]
    dd = d[ii, jj][valid]
    flat_np = (ii * n + jj)[valid].astype(np.int64)
    bins_np = np.searchsorted(BASE_THRESHOLDS, dd, side='right').astype(np.int64)
    truth_np = dd < 8.0
    layer_np = [np.where((gap >= lo) & (gap <= hi))[0].astype(np.int64)
                for lo, hi in ((4, 11), (12, 23), (24, 10 ** 9))]
    p = dict(sid=rec['sample_id'], split=split, n=n,
             sep=torch.from_numpy(sep_np).to(device),
             elig=torch.from_numpy(elig_np).to(device),
             chains=torch.from_numpy(chains_np).to(device),
             flat=torch.from_numpy(flat_np).to(device),
             bins=torch.from_numpy(bins_np).to(device),
             layers=[torch.from_numpy(x).to(device) for x in layer_np],
             pair_count=int(valid.sum()), layer_counts=[int(len(x)) for x in layer_np])
    if need_eval_arrays:
        p.update(flat_np=flat_np, bins_np=bins_np, truth_np=truth_np, layer_np=layer_np)
    return p


def load_split_data(manifest_path, split_tag, split_name, conds, device, need_eval_arrays):
    ids = manifest_ids(manifest_path)
    records = load_registry(ids)
    byid = {r['sample_id']: r for r in records}
    assert len(byid) == len(ids)
    labels = load_labels(ids)
    proteins = [build_protein(byid[sid], labels[sid], split_tag, device, need_eval_arrays) for sid in ids]
    pbyid = {p['sid']: p for p in proteins}
    embs = {cond: load_embeddings_gpu(split_name, cond, ids, byid, device) for cond in conds}
    n_pairs = sum(p['pair_count'] for p in proteins)
    log('split %s: %d proteins, %d eligible labelled pairs, layers=%s' %
        (split_tag, len(ids), n_pairs, [sum(p['layer_counts'][k] for p in proteins) for k in range(3)]))
    return dict(split=split_tag, split_name=split_name, ids=ids, byid=byid, labels=labels,
                proteins=proteins, pbyid=pbyid, embs=embs)


# ---------------- model ----------------
class ESMHead(nn.Module):
    """Frozen-embedding pair head: 640->128 projection, 3*128+16+1 pair features -> 256 -> 90 bins."""

    def __init__(self, in_dim=EMB_DIM, width=128, hidden=256, bins=BINS, sep_max=SEP_MAX, dropout=0.0):
        super().__init__()
        self.width = width; self.bins = bins; self.sep_max = sep_max
        self.proj = nn.Linear(in_dim, width)
        self.sep_embedding = nn.Embedding(sep_max + 1, 16)
        layers = [nn.Linear(3 * width + 16 + 1, hidden), nn.GELU()]
        if dropout > 0:
            layers.append(nn.Dropout(dropout))
        layers.append(nn.Linear(hidden, bins))
        self.pair_head = nn.Sequential(*layers)

    def forward(self, emb, sep, elig, chains):
        h = self.proj(emb)                     # [n, 128]
        n = h.shape[0]
        chunks = []
        for a in range(0, n, 32):              # same 32-row chunking as train.py pair head
            z = min(a + 32, n)
            u = h[a:z, None, :]
            v = h[None, :, :]
            same = (chains[a:z, None] == chains[None, :]).to(h.dtype)[..., None]
            feats = torch.cat([u + v, (u - v).abs(), u * v,
                               self.sep_embedding(sep[a:z].long().clamp(max=self.sep_max)),
                               same], dim=-1)
            chunks.append(self.pair_head(feats))
        logits = torch.cat(chunks, dim=0)      # [n, n, 90]
        logits = (logits + logits.transpose(0, 1)) * 0.5
        return logits.masked_fill(~elig[..., None], 0.)


# ---------------- training / evaluation (faithful re-implementations of train.py) ----------------
def pair_layer_loss(logits, p):
    """Identical to train.py:masked_dist_loss without aux contact: layer-equal CE over 3 gap bands.

    One log_softmax over all eligible pairs + one gather is arithmetically identical to three
    F.cross_entropy calls on the per-layer subsets, and much cheaper.
    """
    zv = logits.reshape(-1, BINS)[p['flat']]
    logp = F.log_softmax(zv.to(torch.float64), dim=-1)
    nll = -logp.gather(1, p['bins'][:, None])[:, 0]
    terms = [nll[sel].mean() for sel in p['layers'] if sel.numel()]
    return torch.stack(terms).mean()


def eval_protein(logits_np, p):
    """Copy of train.py:eval_model per-protein metric block."""
    z = logits_np.reshape(-1, BINS)[p['flat_np']]
    q = z - z.max(1, keepdims=True)
    logp = q - np.log(np.exp(q).sum(1, keepdims=True))
    tgt = p['bins_np']
    ce = -logp[np.arange(len(q)), tgt]
    lay = {}; layer_vals = []
    for name, sel in (('4_11', p['layer_np'][0]), ('12_23', p['layer_np'][1]), ('24_plus', p['layer_np'][2])):
        if len(sel):
            v = float(ce[sel].mean()); lay[name] = dict(count=int(len(sel)), nll=v); layer_vals.append(v)
        else:
            lay[name] = dict(count=0)
    pc = np.exp(logp)[:, :CONTACT_BINS].sum(1)
    truth = p['truth_np']
    tp = int(((pc >= .5) & truth).sum()); fp = int(((pc >= .5) & ~truth).sum()); fn = int(((pc < .5) & truth).sum())
    lay['overall'] = dict(count=int(len(ce)), nll=float(ce.mean()), tp=tp, fp=fp, fn=fn,
                          brier=float(((pc - truth) ** 2).mean()))
    return dict(sample_id=p['sid'], split=p['split'], macro_NLL=float(np.mean(layer_vals)), layers=lay)


def format_metrics(rows):
    def m(key): return float(np.mean([r[key] for r in rows])) if rows else None
    def lm(layer, key):
        return float(np.mean([r['layers'][layer][key] for r in rows if r['layers'].get(layer, {}).get('count')])) \
            if any(r['layers'].get(layer, {}).get('count') for r in rows) else None
    tp = sum(r['layers']['overall']['tp'] for r in rows); fp = sum(r['layers']['overall']['fp'] for r in rows)
    fn = sum(r['layers']['overall']['fn'] for r in rows)
    return dict(macro_NLL=m('macro_NLL'), layers={l: lm(l, 'nll') for l in ('4_11', '12_23', '24_plus')},
                contact=dict(tp=tp, fp=fp, n_r=tp + fp, n_pos=tp + fn,
                             precision=tp / (tp + fp) if tp + fp else 0.,
                             recall=tp / (tp + fn) if tp + fn else 0.))


@torch.no_grad()
def eval_split(model, data, cond, device):
    rows = []
    model.eval()
    for p in data['proteins']:
        emb = data['embs'][cond][p['sid']].float()
        logits = model(emb, p['sep'], p['elig'], p['chains'])
        arr = logits.float().cpu().numpy()
        if not np.isfinite(arr).all():
            raise RuntimeError('non-finite logits for %s' % p['sid'])
        rows.append(eval_protein(arr, p))
    model.train()
    return rows


def build_model(seed, device):
    torch.manual_seed(seed)
    model = ESMHead().to(device)
    return model


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def run_arm(*, split_name, train_data, train_ids, dev_data, fhs_data, cond, seed, budget, out_dir,
            device, lr=1e-3, wd=1e-4, train_manifest=None, embedding_split='train1024',
            protocol_file=REV / 'ANALYSIS_PLAN_AMENDMENT_v4.md'):
    """Train + evaluate one head arm; writes eval_dev/eval_fhs/run_meta/train_curve/checkpoint."""
    out = Path(out_dir)
    assert not out.exists(), ('arm dir exists', str(out))
    out.mkdir(parents=True)
    t0 = time.time(); t_start = datetime.datetime.now().astimezone().isoformat()
    random.seed(seed); np.random.seed(seed)
    torch.manual_seed(seed)
    try:
        torch.use_deterministic_algorithms(True)
        deterministic = True
    except Exception:
        deterministic = False
    model = build_model(seed, device)
    params = sum(p.numel() for p in model.parameters())
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=wd, betas=(.9, .999), eps=1e-8)
    prot_by_sid = {p['sid']: p for p in train_data['proteins']}
    train_prots = [prot_by_sid[s] for s in train_ids]
    assert len(train_prots) == len(train_ids)
    embs_cond = train_data['embs'][cond]
    curve = []
    for epoch in range(1, budget + 1):
        model.train()
        order = list(range(len(train_prots)))
        random.Random(seed + epoch).shuffle(order)
        losses = []
        ep0 = time.time()
        for begin in range(0, len(train_prots), ACCUM):
            group = [train_prots[i] for i in order[begin:begin + ACCUM]]
            opt.zero_grad(set_to_none=True)
            ls = []
            for p in group:
                logits = model(embs_cond[p['sid']].float(), p['sep'], p['elig'], p['chains'])
                loss = pair_layer_loss(logits, p)
                if not bool(torch.isfinite(loss)):
                    raise RuntimeError('non-finite training loss epoch %d %s' % (epoch, p['sid']))
                (loss / ACCUM).backward()
                ls.append(loss.detach())
            gnorm = torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            if not bool(torch.isfinite(gnorm)):
                raise RuntimeError('non-finite grad norm epoch %d' % epoch)
            opt.step()
            losses.append(float(torch.stack(ls).mean()))
        if epoch % 5 == 0 or epoch == budget:
            rows = eval_split(model, dev_data, cond, device)
            mm = format_metrics(rows)
            curve.append(dict(epoch=epoch, train_loss=float(np.mean(losses)),
                              dev_macro_NLL=mm['macro_NLL'], dev_layers=mm['layers'],
                              epoch_seconds=time.time() - ep0))
            log('  [%s b%d %s s%d] epoch %d/%d train=%.6f dev=%.6f (%.1fs)' %
                (split_name, budget, cond, seed, epoch, budget, curve[-1]['train_loss'],
                 mm['macro_NLL'], curve[-1]['epoch_seconds']))
        else:
            log('  [%s b%d %s s%d] epoch %d/%d train=%.6f (%.1fs)' %
                (split_name, budget, cond, seed, epoch, budget, float(np.mean(losses)), time.time() - ep0))
    dev_rows = eval_split(model, dev_data, cond, device)
    fhs_rows = eval_split(model, fhs_data, cond, device)
    dev_metrics = format_metrics(dev_rows); fhs_metrics = format_metrics(fhs_rows)
    meta = dict(variant='esm_head', split_name=split_name, train_n=len(train_ids), cond=cond, seed=seed,
                budget=budget, device=str(device), params=params,
                head=dict(projection=[EMB_DIM, 128], pair_features='sum/diff/product (3x128) + sep16 + same_chain',
                          mlp=[401, 256, BINS], dropout=0.0, frozen_backbone=EMB_MODEL, embedding_dim=EMB_DIM,
                          embedding_dtype='float16', fine_tuning=False),
                protocol=dict(optimizer='AdamW', lr=lr, weight_decay=wd, betas=[.9, .999], eps=1e-8,
                              effective_batch=ACCUM, micro_batch=1, grad_clip=1.0,
                              shuffle='random.Random(seed+epoch)', loss='90-bin layer-equal CE (gaps 4-11/12-23/24+)',
                              epochs=budget, bins=BINS, contact_bins=CONTACT_BINS,
                              deterministic=deterministic),
                embeddings_true=str(embeddings_path(embedding_split, 'true')),
                embeddings_shuffled=str(embeddings_path(embedding_split, 'shuffled')),
                train_manifest=str(train_manifest) if train_manifest else None,
                dev_manifest=str(DATA / 'dev66_manifest.json'),
                fhs_manifest=str(S1 / 'FHS512_MANIFEST.csv'),
                protocol_sha256=sha256_file(protocol_file),
                created=t_start, finished=datetime.datetime.now().astimezone().isoformat(),
                runtime_seconds=time.time() - t0, torch=torch.__version__,
                cuda=torch.cuda.is_available(), cuda_device=torch.cuda.get_device_name(0) if torch.cuda.is_available() else None)
    (out / 'run_meta.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
    (out / 'eval_dev.json').write_text(json.dumps(dict(per_protein=dev_rows, metrics=dev_metrics), ensure_ascii=False), encoding='utf-8')
    (out / 'eval_fhs.json').write_text(json.dumps(dict(per_protein=fhs_rows, metrics=fhs_metrics), ensure_ascii=False), encoding='utf-8')
    (out / 'train_curve.json').write_text(json.dumps(curve, indent=2), encoding='utf-8')
    torch.save(dict(model=model.state_dict(), variant='esm_head', split_name=split_name, cond=cond,
                    seed=seed, budget=budget), out / 'checkpoint.pt')
    log('DONE %s b%d %s s%d dev=%.5f fhs=%.5f params=%d sec=%.1f' %
        (split_name, budget, cond, seed, dev_metrics['macro_NLL'], fhs_metrics['macro_NLL'], params, time.time() - t0))
    del model, opt
    if device.type == 'cuda':
        torch.cuda.empty_cache()
    return dict(dev=dev_metrics, fhs=fhs_metrics, meta=meta, curve=curve)


def prepare_all(device, sizes=(1024,), conds=('true', 'shuffled')):
    """Load dev66 / FHS512 (eval structures) and the train1024 pool (subset for smaller budgets)."""
    dev_data = load_split_data(DATA / 'dev66_manifest.json', 'dev', 'dev66', conds, device, True)
    fhs_data = load_split_data(S1 / 'FHS512_MANIFEST.csv', 'fhs', 'fhs512', conds, device, True)
    train_data = load_split_data(DATA / 'train1024_manifest.json', 'train', 'train1024', conds, device, False)
    return dict(dev66=dev_data, fhs512=fhs_data, train1024=train_data)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--split', default='train1024', choices=['train1024', 'train128'])
    ap.add_argument('--cond', required=True, choices=['true', 'shuffled'])
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--budget', type=int, required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--device', default='cuda')
    a = ap.parse_args()
    device = torch.device(a.device)
    t0 = time.time()
    data = prepare_all(device, conds=('true', 'shuffled'))
    if a.split == 'train1024':
        train_ids = data['train1024']['ids']
    else:
        train_ids = manifest_ids(DATA / 'train128_manifest.json')
        log('train128 subset of train1024: %s' % (set(train_ids) <= set(data['train1024']['ids'])))
    run_arm(split_name=a.split, train_data=data['train1024'], train_ids=train_ids,
            dev_data=data['dev66'], fhs_data=data['fhs512'], cond=a.cond, seed=a.seed,
            budget=a.budget, out_dir=a.out, device=device,
            train_manifest=DATA / ('%s_manifest.json' % a.split), embedding_split='train1024')
    log('total %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
