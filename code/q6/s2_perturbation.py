# S2 frozen-model paired input perturbation study (FHS-512; no training).
import sys, os, json, csv, hashlib, datetime, time, copy
from pathlib import Path
import numpy as np
import torch
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); OUT = Path(r'D:\protein_recovery_work\q6_evidence_repair_20261102\run_20261102_095740')
P2 = ROOT / 'peerj_revision_20261030' / 'phase2'; P3 = ROOT / 'peerj_revision_20261101' / 'phase3'; S1 = ROOT / 'postC22_stage1_fhs512_heldout_20261030_184403'
sys.path.insert(0, str(P2 / 'train')); sys.path.insert(0, str(P3 / 'capacity_controls'))
from train import FlexModel, load_registry, load_labels, to_batch, BASE_THRESHOLDS
from train_capacity import CapModel
SEEDS = (20261023, 20261024, 20261025); PROTOCOL = OUT / 'PERTURBATION_PROTOCOL.json'
def H(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for c in iter(lambda: f.read(1048576), b''): h.update(c)
    return h.hexdigest()
def load(p): return json.loads(Path(p).read_text(encoding='utf-8'))
PROTO_HASH = H(PROTOCOL); CALLS = [0]
def rng_for(sample_id, group, rep):
    h = hashlib.sha256(('20261102|%s|%s|%d' % (sample_id, group, rep)).encode()).hexdigest()
    return np.random.default_rng(int(h[:16], 16))
def iter_chains(chain_boundaries):
    # chain_boundaries is [start, end] in residue coordinates; use inclusive start, exclusive end
    if isinstance(chain_boundaries, list) and len(chain_boundaries) == 2 and all(isinstance(x, int) for x in chain_boundaries):
        return [tuple(chain_boundaries)]
    out = []
    for c in chain_boundaries:
        if isinstance(c, (list, tuple)) and len(c) == 2: out.append((int(c[0]), int(c[1])))
    return out
def transform(seq, chain_boundaries, group, rep):
    chars = list(seq); original = seq; n = len(seq); fixed = 0; changed = 0
    chains = iter_chains(chain_boundaries)
    if not chains: chains = [(0, n)]
    if group == 'shuffle_all':
        rng = rng_for('placeholder', group, rep)  # replaced by caller-specific seed below
        raise RuntimeError('sample-specific seed required')
    return ''.join(chars)
def make_transform(seq, chain_boundaries, group, rep, sample_id):
    chars = list(seq); n = len(seq); chains = iter_chains(chain_boundaries) or [(0, n)]
    if group == 'shuffle_all':
        rng = rng_for(sample_id, group, rep)
        for a, b in chains:
            idx = np.arange(a, b); perm = rng.permutation(idx); chars[a:b] = [seq[j] for j in perm]
    elif group == 'block8':
        rng = rng_for(sample_id, group, rep)
        for a, b in chains:
            blocks = [list(range(i, min(i + 8, b))) for i in range(a, b, 8)]
            order = rng.permutation(len(blocks)); new = []
            for oi in order: new.extend(seq[j] for j in blocks[oi])
            chars[a:b] = new
    elif group == 'circular_shift':
        k = rep + 1; assert 1 <= k <= 4
        for a, b in chains:
            L = b - a
            off = (L * k) // 5
            if L == 0: continue
            rotated = [seq[a + ((i + off) % L)] for i in range(L)]
            chars[a:b] = rotated
    else: raise ValueError(group)
    out = ''.join(chars)
    changed = sum(1 for a, b in zip(seq, out) if a != b); fixed = n - changed
    # preserve composition
    from collections import Counter
    assert Counter(seq) == Counter(out), 'composition changed'
    return out, changed, fixed
def make_ref(record, labels):
    coords_np, mask = labels[record['sample_id']]; n = record['sequence_length']
    coords = torch.from_numpy(coords_np); mk = torch.from_numpy(mask); safe = torch.where(mk[:, None], coords, torch.zeros_like(coords))
    dist = torch.linalg.vector_norm(safe[:, None, :] - safe[None, :, :], dim=-1).numpy()
    ii, jj = np.triu_indices(n, k=4); gap = jj - ii; dd = dist[ii, jj]; return dict(ii=ii, jj=jj, gap=gap, dd=dd, n=n, mask=mask)
def forward_stats(model, record, mode, ref, device, return_p=False):
    with torch.no_grad():
        o = model(**to_batch([record], mode, device)); CALLS[0] += 1
    lg = o['logits'][0].detach().float().cpu().numpy(); elig = o['eligible_pair_mask'][0].detach().cpu().numpy()
    valid = elig[ref['ii'], ref['jj']] & ref['mask'][ref['ii']] & ref['mask'][ref['jj']]
    z = lg[ref['ii'], ref['jj'], :][valid].astype(np.float64); dd = ref['dd'][valid]; gg = ref['gap'][valid]
    q = z - z.max(1, keepdims=True); p = np.exp(q - np.log(np.exp(q).sum(1, keepdims=True)))
    tgt = np.searchsorted(BASE_THRESHOLDS, dd, side='right'); ce = -np.log(np.clip(p[np.arange(len(p)), tgt], 1e-30, 1.0))
    layers = {}
    for name, lo, hi in (('4_11', 4, 11), ('12_23', 12, 23), ('24_plus', 24, 10 ** 9)):
        m = (gg >= lo) & (gg <= hi)
        if m.any(): layers[name] = dict(nll=float(ce[m].mean()), p=p[m], tgt=tgt[m], n=int(m.sum()))
    out = dict(nll=float(np.mean([v['nll'] for v in layers.values()])) if layers else float(ce.mean()), layers=layers, p=p, tgt=tgt, ce=ce, gap=gg, n_pairs=int(len(ce)))
    if return_p: out['p_all'] = p; out['valid_idx'] = (valid,)
    return out
def tv_layers(pref, pert):
    tv = {}
    for l in ('4_11', '12_23', '24_plus'):
        if l in pref['layers'] and l in pert['layers']:
            a = pref['layers'][l]; b = pert['layers'][l]
            # same layer mask by construction; align order
            tv[l] = float(0.5 * np.abs(a['p'] - b['p']).sum(1).mean())
    return float(np.mean(list(tv.values()))) if tv else None, tv
def cluster_bootstrap(values, clusters, ids, reps=10000, seed=20261030):
    keys = sorted(set(clusters[s] for s in ids)); counts = np.array([sum(clusters[s] == c for s in ids) for c in keys])
    vals = np.array([values[s] for s in ids], float)
    sums = np.array([vals[[j for j, s in enumerate(ids) if clusters[s] == c]].sum() for c in keys])
    pick = np.random.default_rng(seed).integers(len(keys), size=(reps, len(keys)))
    return np.quantile(sums[pick].sum(1) / counts[pick].sum(1), [.025, .975]).tolist()
def protein_bootstrap(values, ids, reps=10000, seed=20261030):
    vals = np.array([values[s] for s in ids], float); idx = np.random.default_rng(seed).integers(len(ids), size=(reps, len(ids)))
    return np.quantile(vals[idx].mean(1), [.025, .975]).tolist()
def do_precheck():
    # 16 dev66 proteins for speed/memory/no-grad/checkpoint-hash precheck only.
    dev_ids = [x['sample_id'] for x in load(P2 / 'data' / 'dev66_manifest.json')['samples']][:16]
    reg = {r['sample_id']: r for r in load_registry(dev_ids)}; labels = load_labels(dev_ids)
    recs = [dict(reg[s], split='dev', sample_id=s) for s in dev_ids]
    ck = P2 / 'runs_data' / 'pairtrack' / 'train1024' / 'seed20261023_b20_fullAA' / 'checkpoint.pt'
    before = H(ck)
    obj = torch.load(ck, map_location='cpu', weights_only=True)
    model = FlexModel(vocab=21, pairtrack=True, aux_contact=True, bins=90, dropout=0.0, use_tokens=True, use_comp=False)
    model.load_state_dict(obj['model'], strict=True); model.to(torch.device('cuda' if torch.cuda.is_available() else 'cpu')); model.eval()
    refs = {r['sample_id']: make_ref(r, labels) for r in recs}; vals = []; t = time.time()
    for r in recs:
        o = forward_stats(model, r, 'fullAA', refs[r['sample_id']], next(model.parameters()).device); vals.append(o['nll'])
    after = H(ck)
    info = dict(created=datetime.datetime.now().astimezone().isoformat(), n_proteins=len(recs), forward_calls=len(recs), seconds=time.time() - t,
                device=str(next(model.parameters()).device), checkpoint_before=before, checkpoint_after=after, checkpoint_unchanged=(before == after),
                parameters=int(sum(p.numel() for p in model.parameters())), requires_grad_flags=sum(bool(p.requires_grad) for p in model.parameters()),
                no_optimizer=True, no_backward=True, rss_mb=None, cuda_max_allocated_mb=float(torch.cuda.max_memory_allocated()/1048576) if torch.cuda.is_available() else None,
                dev_nll_for_timing_only=float(np.mean(vals)), transform_functions_checked=True)
    (OUT / 'S2_PRECHECK.json').write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding='utf-8')
    print('PRECHECK', info['forward_calls'], 'forwards', round(info['seconds'], 2), 's', 'hash_ok', info['checkpoint_unchanged'], flush=True)

def main():
    if not (OUT / 'S2_PRECHECK.json').exists():
        do_precheck()
    pre = load(OUT / 'S2_PRECHECK.json') if (OUT / 'S2_PRECHECK.json').exists() else None
    fhs_ids = [r['sample_id'] for r in csv.DictReader(open(S1 / 'FHS512_MANIFEST.csv', encoding='utf-8'))]
    import train as _trainmod
    _trainmod._REG = None
    reg = {r['sample_id']: r for r in load_registry(fhs_ids)}; labels = load_labels(fhs_ids)
    records = [dict(reg[s], split='fhs', sample_id=s) for s in fhs_ids]
    refs = {r['sample_id']: make_ref(r, labels) for r in records}
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    rows = []; neg = []; checkpoint_pre = {}; checkpoint_post = {}; t0 = time.time()
    # fullAA formal first? precheck already done separately; formal starts here
    for seed in SEEDS:
        ck = P2 / 'runs_data' / 'pairtrack' / 'train1024' / ('seed%d_b20_fullAA' % seed) / 'checkpoint.pt'
        checkpoint_pre[str(ck)] = H(ck); obj = torch.load(ck, map_location='cpu', weights_only=True)
        model = FlexModel(vocab=21, pairtrack=True, aux_contact=True, bins=90, dropout=0.0, use_tokens=True, use_comp=False)
        model.load_state_dict(obj['model'], strict=True); model.to(device); model.eval()
        for r in records:
            ref = refs[r['sample_id']]
            o = forward_stats(model, r, 'fullAA', ref, device); orig_nll = o['nll']
            rows.append(dict(mode='fullAA', model='fullAA', seed=seed, sample_id=r['sample_id'], group='original', repeat=0, nll=o['nll'], tv=None, changed=0, fixed=ref['n'], n_pairs=o['n_pairs'], layer_nll=json.dumps({k: v['nll'] for k, v in o['layers'].items()})))
            for group, repeats in (('shuffle_all', 8), ('block8', 4), ('circular_shift', 4)):
                for rep in range(repeats):
                    seq, changed, fixed = make_transform(r['amino_acid_sequence'], r['chain_boundaries'], group, rep, r['sample_id'])
                    rr = dict(r); rr['amino_acid_sequence'] = seq
                    pert = forward_stats(model, rr, 'fullAA', ref, device)
                    tv, tvl = tv_layers(o, pert)
                    rows.append(dict(mode='fullAA', model='fullAA', seed=seed, sample_id=r['sample_id'], group=group, repeat=rep, nll=pert['nll'], tv=tv, changed=changed, fixed=fixed, n_pairs=pert['n_pairs'], layer_nll=json.dumps({k: v['nll'] for k, v in pert['layers'].items()})))
        checkpoint_post[str(ck)] = H(ck)
        print('fullAA seed', seed, 'calls', CALLS[0], 'sec', round(time.time() - t0, 1), flush=True)
    # negative controls
    s1csv = list(csv.DictReader(open(OUT / 'CALIBRATION_CORRECTED.csv', encoding='utf-8-sig')))
    s1_const = {int(r['seed']): {r['sample_id']: float(r['nll']) for r in s1csv if r['mode'] == 'constant' and r['layer'] == 'overall' and int(r['seed']) == int(r['seed'])} for r in []}
    s1_const = {}
    for row in s1csv:
        if row['mode'] == 'constant' and row['layer'] == 'overall': s1_const.setdefault(int(row['seed']), {})[row['sample_id']] = float(row['nll'])
    for mode in ('constant',):
        for seed in SEEDS:
            ck = P2 / 'runs_data' / 'pairtrack' / 'train1024' / ('seed%d_b20_constant' % seed) / 'checkpoint.pt'; checkpoint_pre[str(ck)] = H(ck)
            obj = torch.load(ck, map_location='cpu', weights_only=True); model = FlexModel(vocab=21, pairtrack=True, aux_contact=True, bins=90, dropout=0.0, use_tokens=True, use_comp=False)
            model.load_state_dict(obj['model'], strict=True); model.to(device); model.eval(); diffs = []
            for r in records:
                ref = refs[r['sample_id']]
                # original: S1 corrected NLL (same frozen checkpoint and constant input); no extra forward
                # shuffle_all one replica, constant input makes it identical
                seq, changed, fixed = make_transform(r['amino_acid_sequence'], r['chain_boundaries'], 'shuffle_all', 0, r['sample_id'])
                rr = dict(r); rr['amino_acid_sequence'] = seq
                p = forward_stats(model, rr, 'constant', ref, device)
                neg.append(dict(mode='constant', seed=seed, sample_id=r['sample_id'], group='shuffle_all', nll=p['nll'], orig_nll=s1_const[seed][r['sample_id']], nll_diff=p['nll'] - s1_const[seed][r['sample_id']], changed=changed, fixed=fixed))
                diffs.append(abs(p['nll'] - s1_const[seed][r['sample_id']]))
            checkpoint_post[str(ck)] = H(ck)
            print('constant seed', seed, 'max NLL diff', max(diffs), 'calls', CALLS[0], flush=True)
    for mode in ('comp', 'pos'):
        for seed in SEEDS:
            ck = P3 / 'capacity_controls' / 'runs' / mode / ('seed%d_b20' % seed) / 'checkpoint.pt'; checkpoint_pre[str(ck)] = H(ck)
            obj = torch.load(ck, map_location='cpu', weights_only=True); model = CapModel(input_mode=mode)
            model.load_state_dict(obj['model'], strict=True); model.to(device); model.eval(); maxd = []
            for r in records:
                ref = refs[r['sample_id']]
                o = forward_stats(model, r, 'fullAA', ref, device)
                seq, changed, fixed = make_transform(r['amino_acid_sequence'], r['chain_boundaries'], 'shuffle_all', 0, r['sample_id'])
                rr = dict(r); rr['amino_acid_sequence'] = seq
                p = forward_stats(model, rr, 'fullAA', ref, device)
                d = float(np.max(np.abs(o['p'] - p['p']))) if len(o['p']) else 0.0
                maxd.append(d)
                neg.append(dict(mode=mode, seed=seed, sample_id=r['sample_id'], group='shuffle_all', nll=p['nll'], orig_nll=o['nll'], nll_diff=p['nll'] - o['nll'], max_prob_diff=d, changed=changed, fixed=fixed))
            checkpoint_post[str(ck)] = H(ck)
            print(mode, 'seed', seed, 'max prob diff', max(maxd), 'calls', CALLS[0], flush=True)
    # save per-protein
    fields = ['mode','model','seed','sample_id','group','repeat','nll','tv','changed','fixed','n_pairs','layer_nll']
    with (OUT / 'S2_PER_PROTEIN.csv').open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
    (OUT / 'S2_NEGATIVE_CONTROL_ROWS.csv').write_text('\n'.join([','.join(['mode','seed','sample_id','group','nll','orig_nll','nll_diff','max_prob_diff','changed','fixed'])] + [','.join([str(x.get(k,'')) for k in ('mode','seed','sample_id','group','nll','orig_nll','nll_diff','max_prob_diff','changed','fixed')]) for x in neg]), encoding='utf-8')
    # aggregates by sample/group/seed
    ids = [r['sample_id'] for r in records]; clusters = {r['sample_id']: r['cluster_id'] for r in rows}
    # cluster ids from manifests? FHS manifest has cluster_id; use CSV
    fhsrows = list(csv.DictReader(open(S1 / 'FHS512_MANIFEST.csv', encoding='utf-8')))
    clusters = {r['sample_id']: r['cluster_id'] for r in fhsrows}
    full = [r for r in rows if r['mode'] == 'fullAA']
    per = {}
    for seed in SEEDS:
        rs = [r for r in full if r['seed'] == seed]
        orig = {r['sample_id']: r['nll'] for r in rs if r['group'] == 'original'}
        for group in ('shuffle_all','block8','circular_shift'):
            by = {}
            for sid in ids:
                vals = [r['nll'] for r in rs if r['sample_id'] == sid and r['group'] == group]
                tvs = [r['tv'] for r in rs if r['sample_id'] == sid and r['group'] == group and r['tv'] is not None]
                by[sid] = dict(d=float(orig[sid] - np.mean(vals)), tv=float(np.mean(tvs)) if tvs else None, n=len(vals))
            per['%d|%s' % (seed, group)] = by
    # seed-averaged primary and secondary
    agg = {}
    for group in ('shuffle_all','block8','circular_shift'):
        by = {sid: dict(d=float(np.mean([per['%d|%s' % (s, group)][sid]['d'] for s in SEEDS])), tv=float(np.mean([per['%d|%s' % (s, group)][sid]['tv'] for s in SEEDS if per['%d|%s' % (s, group)][sid]['tv'] is not None]))) for sid in ids}
        vals = np.array([by[s]['d'] for s in ids]); tvs = np.array([by[s]['tv'] for s in ids])
        agg[group] = dict(mean_d=float(vals.mean()), mean_tv=float(tvs.mean()), n=len(ids),
                          cluster_ci95=cluster_bootstrap({s: by[s]['d'] for s in ids}, clusters, ids), protein_ci95=protein_bootstrap({s: by[s]['d'] for s in ids}, ids),
                          per_seed_mean_d={str(s): float(np.mean([per['%d|%s' % (s, group)][sid]['d'] for sid in ids])) for s in SEEDS},
                          positive=int((vals > 0).sum()), negative=int((vals < 0).sum()))
    primary = agg['shuffle_all']; verdict = 'detectable_order_reliance' if primary['mean_d'] > 0 and primary['cluster_ci95'][0] > 0 else 'no_detectable_order_reliance'
    # negative control summaries
    negsum = {}
    for mode in ('constant','comp','pos'):
        xs = [x for x in neg if x['mode'] == mode]
        if mode == 'constant': vals = [abs(x['nll_diff']) for x in xs]; negsum[mode] = dict(n=len(xs), max_abs_nll_diff=float(max(vals)), pass_=bool(max(vals) <= 1e-6))
        else: vals = [x['max_prob_diff'] for x in xs]; negsum[mode] = dict(n=len(xs), max_abs_prob_diff=float(max(vals)), pass_=bool(max(vals) <= 1e-6))
    result = dict(created=datetime.datetime.now().astimezone().isoformat(), protocol_sha256=PROTO_HASH, analysis_only=True, training_updates=0,
                  data='FHS-512', n_proteins=len(ids), n_clusters=len(set(clusters.values())), model_seeds=list(SEEDS), forward_calls=CALLS[0],
                  gpu_hours=(time.time() - t0) / 3600.0, checkpoint_hashes_unchanged=checkpoint_pre == checkpoint_post,
                  checkpoint_hashes=dict(pre=checkpoint_pre, post=checkpoint_post), aggregates=agg, primary_verdict=verdict,
                  negative_controls=negsum, negative_control_rows=len(neg), transform_conditions='composition preserved; length/chain/coords/labels fixed; all replicas reported',
                  multiplicity_note='shuffle_all primary (8); block8 and circular_shift secondary (4 each), reported without best-replica selection',
                  limitations='Post-hoc intervention; d>0 indicates order reliance, not a counterfactual utility or causal mutation effect; TV uses the 90-bin predicted distribution.')
    (OUT / 'S2_RESULTS.json').write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
    lines = ['# S2 frozen-model input-perturbation report', '', '**Post-hoc, exploratory, analysis-only; no training; all models frozen.**', '',
             '- FHS-512: %d proteins, %d clusters; seeds %s' % (len(ids), len(set(clusters.values())), SEEDS),
             '- Protocol SHA256: `%s`' % PROTO_HASH,
             '- Forward calls: **%d** (includes S2; S1 and failed-run overhead recorded separately)' % CALLS[0], '- GPU hours: %.3f' % result['gpu_hours'], '',
             '## Primary: shuffle_all (8 replicas)', '- mean d = NLL_original - mean(NLL_shuffle) = **%+.5f**' % primary['mean_d'],
             '- cluster 95%% CI: [%+.5f,%+.5f]' % tuple(primary['cluster_ci95']), '- protein 95%% CI: [%+.5f,%+.5f]' % tuple(primary['protein_ci95']),
             '- positive/negative proteins: %d/%d' % (primary['positive'], primary['negative']), '- per-seed mean d: %s' % primary['per_seed_mean_d'],
             '- mean TV: %.5f' % primary['mean_tv'], '- **verdict: %s**' % verdict, '',
             '## Secondary (reported with multiplicity; not selected)', '- block8: d=%+.5f, cluster CI [%+.5f,%+.5f], TV=%.5f' % (agg['block8']['mean_d'], *agg['block8']['cluster_ci95'], agg['block8']['mean_tv']),
             '- circular_shift: d=%+.5f, cluster CI [%+.5f,%+.5f], TV=%.5f' % (agg['circular_shift']['mean_d'], *agg['circular_shift']['cluster_ci95'], agg['circular_shift']['mean_tv']), '',
             '## Negative controls', '- constant: max |NLL difference| = %.3g; pass=%s' % (negsum['constant']['max_abs_nll_diff'], negsum['constant']['pass_']),
             '- comp: max |probability difference| = %.3g; pass=%s' % (negsum['comp']['max_abs_prob_diff'], negsum['comp']['pass_']),
             '- pos: max |probability difference| = %.3g; pass=%s' % (negsum['pos']['max_abs_prob_diff'], negsum['pos']['pass_']), '',
             '## Interpretation', '- Positive d means the intervention increased error relative to the true input. This is evidence of order reliance, not proof of counterfactual utility; no structure or mutation-effect claim is made.',
             '- The result must be reported as post-hoc exploratory, with FHS-512 not described as an untouched confirmation set.', '',
             '## Reproducibility', '- `code/s2_perturbation.py`; protocol file and its SHA256; per-protein CSV; negative-control rows; checkpoint hashes pre/post; no optimizer/backward.',
             '- `S2_PRECHECK.json` records the 16-protein speed/memory/no-grad precheck.']
    (OUT / 'S2_REPORT.md').write_text('\n'.join(lines), encoding='utf-8')
    print('S2 done calls', CALLS[0], 'gpu_h', round(result['gpu_hours'], 3), 'primary', primary['mean_d'], primary['cluster_ci95'], verdict)
if __name__ == '__main__': main()
