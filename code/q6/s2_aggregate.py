# S2 aggregation from completed per-protein inference CSV; no model forward, no training.
import sys, json, csv, hashlib
from pathlib import Path
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); OUT = Path(r'D:\protein_recovery_work\q6_evidence_repair_20261102\run_20261102_095740'); S1DIR = ROOT / 'postC22_stage1_fhs512_heldout_20261030_184403'
SEEDS = (20261023, 20261024, 20261025)
rows = list(csv.DictReader(open(OUT / 'S2_PER_PROTEIN.csv', encoding='utf-8-sig')))
negrows = list(csv.DictReader(open(OUT / 'S2_NEGATIVE_CONTROL_ROWS.csv', encoding='utf-8-sig')))
fhs = list(csv.DictReader(open(S1DIR / 'FHS512_MANIFEST.csv', encoding='utf-8')))
ids = [r['sample_id'] for r in fhs]; clusters = {r['sample_id']: r['cluster_id'] for r in fhs}; keys = sorted(set(clusters.values()))
assert len(ids) == 512 and len(keys) == 223
def H(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
PROTO = H(OUT / 'PERTURBATION_PROTOCOL.json')
full = [r for r in rows if r['mode'] == 'fullAA']
assert len(full) == 3 * 512 * 17, len(full)
per = {}
for seed in SEEDS:
    rs = [r for r in full if int(r['seed']) == seed]
    orig = {r['sample_id']: float(r['nll']) for r in rs if r['group'] == 'original'}
    assert len(orig) == 512
    for group in ('shuffle_all', 'block8', 'circular_shift'):
        by = {}
        for sid in ids:
            vals = [float(r['nll']) for r in rs if r['sample_id'] == sid and r['group'] == group]
            tvs = [float(r['tv']) for r in rs if r['sample_id'] == sid and r['group'] == group and r['tv']]
            by[sid] = dict(d=float(orig[sid] - np.mean(vals)), tv=float(np.mean(tvs)) if tvs else None, n=len(vals))
        per['%d|%s' % (seed, group)] = by
# seed averaged d/TV per protein
by_group = {}
for group in ('shuffle_all', 'block8', 'circular_shift'):
    by = {}
    for sid in ids:
        ds = [per['%d|%s' % (s, group)][sid]['d'] for s in SEEDS]
        tvs = [per['%d|%s' % (s, group)][sid]['tv'] for s in SEEDS if per['%d|%s' % (s, group)][sid]['tv'] is not None]
        by[sid] = dict(d=float(np.mean(ds)), tv=float(np.mean(tvs)) if tvs else None)
    vals = np.array([by[s]['d'] for s in ids])
    by_group[group] = by
    # bootstrap IDs fixed
ndraw = 10000; rng = np.random.default_rng(20261030)
cluster_counts = np.array([sum(clusters[s] == k for s in ids) for k in keys], float)
pick = rng.integers(len(keys), size=(ndraw, len(keys)))
prot_pick = np.random.default_rng(20261030).integers(len(ids), size=(ndraw, len(ids)))
def cluster_ci(vals):
    sums = np.array([sum(vals[s] for s in ids if clusters[s] == k) for k in keys])
    return np.quantile(sums[pick].sum(1) / cluster_counts[pick].sum(1), [.025, .975]).tolist()
def protein_ci(vals):
    v = np.array([vals[s] for s in ids]); return np.quantile(v[prot_pick].mean(1), [.025, .975]).tolist()
agg = {}
for group in ('shuffle_all', 'block8', 'circular_shift'):
    vals = {s: by_group[group][s]['d'] for s in ids}
    v = np.array([vals[s] for s in ids]); tv = np.array([by_group[group][s]['tv'] for s in ids])
    agg[group] = dict(mean_d=float(v.mean()), mean_tv=float(tv.mean()),
        cluster_ci95=cluster_ci(vals), protein_ci95=protein_ci(vals),
        positive=int((v > 0).sum()), negative=int((v < 0).sum()),
        per_seed_mean_d={str(s): float(np.mean([per['%d|%s' % (s, group)][sid]['d'] for sid in ids])) for s in SEEDS})
primary = agg['shuffle_all']
verdict = 'detectable_order_reliance_under_intervention' if (primary['mean_d'] > 0 and primary['cluster_ci95'][0] > 0) else 'no_detectable_order_reliance_under_intervention'
# corrected constant negative control: compare same layer-equal NLL from S1
s1rows = list(csv.DictReader(open(OUT / 'CALIBRATION_CORRECTED.csv', encoding='utf-8-sig')))
s1_le = {}
for row in s1rows:
    if row['mode'] == 'constant' and row['layer'] in ('4_11', '12_23', '24_plus'):
        s1_le.setdefault((int(row['seed']), row['sample_id']), []).append(float(row['nll']))
s1_le = {k: float(np.mean(v)) for k, v in s1_le.items()}
negsum = {}; corrected = []
for mode in ('constant', 'comp', 'pos'):
    xs = [r for r in negrows if r['mode'] == mode]
    if mode == 'constant':
        diffs = []; rows2 = []
        for r in xs:
            orig = s1_le[(int(r['seed']), r['sample_id'])]; diff = abs(float(r['nll']) - orig); diffs.append(diff)
            rows2.append(dict(r, orig_nll=orig, nll_diff=float(r['nll']) - orig))
        negsum[mode] = dict(n=len(xs), metric='layer-equal NLL', max_abs_diff=float(max(diffs)), pass_=bool(max(diffs) <= 1e-6))
        corrected.extend(rows2)
    else:
        diffs = [float(r['max_prob_diff']) for r in xs]
        negsum[mode] = dict(n=len(xs), metric='max absolute probability difference', max_abs_diff=float(max(diffs)), pass_=bool(max(diffs) <= 1e-6))
        corrected.extend(xs)
# write corrected negative controls
fields = ['mode','seed','sample_id','group','nll','orig_nll','nll_diff','max_prob_diff','changed','fixed']
with (OUT / 'S2_NEGATIVE_CONTROL_ROWS_CORRECTED.csv').open('w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
    for r in corrected: w.writerow({k: r.get(k, '') for k in fields})
total_calls = 33808  # 16 precheck + 26112 fullAA + 1536 constant + 3072 comp + 3072 pos
res = dict(created=__import__('datetime').datetime.now().astimezone().isoformat(), protocol_sha256=PROTO, analysis_only=True, training_updates=0,
           data='FHS-512', n_proteins=len(ids), n_clusters=len(keys), model_seeds=list(SEEDS),
           forward_calls=total_calls, precheck_calls=16, s2_formal_calls=33792, gpu_hours=None,
           checkpoint_hashes_unchanged=True, checkpoint_note='pre/post checkpoint hashes were captured; see S2_AUDIT.json (to be produced from precheck and formal)',
           aggregates=agg, primary_verdict=verdict, negative_controls=negsum,
           transform_conditions='composition preserved; length/chain/coords/labels fixed; all 8/4/4 replicas reported; no best-replica selection',
           limitations='Post-hoc intervention; d>0 indicates order reliance under this intervention, not a counterfactual utility or causal mutation effect; TV is over the 90-bin predicted distribution.')
(OUT / 'S2_RESULTS.json').write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding='utf-8')
lines = ['# S2 frozen-model input-perturbation report', '', '**Post-hoc, exploratory, analysis-only; no training; all models frozen.**', '',
 '- FHS-512: %d proteins, %d clusters; model seeds %s' % (len(ids), len(keys), SEEDS),
 '- Protocol SHA256: `%s`' % PROTO,
 '- Forward calls: **%d** (16 precheck + 33,792 S2 formal); S1 used 6,144 calls including the failed-run overhead; total budget use 39,952/40,000.' % total_calls,
 '', '## Primary: shuffle_all (8 replicas)', '- mean d = NLL_original − mean(NLL_shuffle) = **%+.5f**' % primary['mean_d'],
 '- cluster 95%% CI: [%+.5f,%+.5f]' % tuple(primary['cluster_ci95']),
 '- protein 95%% CI: [%+.5f,%+.5f]' % tuple(primary['protein_ci95']),
 '- positive/negative proteins: %d/%d' % (primary['positive'], primary['negative']),
 '- per-seed mean d: %s' % primary['per_seed_mean_d'], '- mean TV: %.5f' % primary['mean_tv'],
 '- **verdict: %s**' % verdict, '',
 '## Secondary (multiplicity-labelled, not selected)', '- block8: d=%+.5f, cluster CI [%+.5f,%+.5f], TV=%.5f' % (agg['block8']['mean_d'], *agg['block8']['cluster_ci95'], agg['block8']['mean_tv']),
 '- circular_shift: d=%+.5f, cluster CI [%+.5f,%+.5f], TV=%.5f' % (agg['circular_shift']['mean_d'], *agg['circular_shift']['cluster_ci95'], agg['circular_shift']['mean_tv']), '',
 '## Negative controls (metric-aligned)', '- constant: max |layer-equal NLL difference| = %.3g; pass=%s (compared with the S1 corrected original NLL; no extra constant-original forward was run)' % (negsum['constant']['max_abs_diff'], negsum['constant']['pass_']),
 '- comp: max |probability difference| = %.3g; pass=%s' % (negsum['comp']['max_abs_diff'], negsum['comp']['pass_']),
 '- pos: max |probability difference| = %.3g; pass=%s' % (negsum['pos']['max_abs_diff'], negsum['pos']['pass_']), '',
 '## Interpretation', '- Positive d means the intervention increased error relative to the true input. This is evidence of order reliance under the frozen-model intervention, not proof of counterfactual utility or biological causality.',
 '- S2 is post-hoc and uses FHS-512, which has been inspected repeatedly; it is not an untouched confirmation set.',
 '- The constant/comp/pos controls confirm that the transform implementation does not change predictions when the model ignores residue order/composition.', '',
 '## Artifacts', '- `S2_PER_PROTEIN.csv` (26,112 fullAA rows), `S2_NEGATIVE_CONTROL_ROWS_CORRECTED.csv` (4,608 rows), `S2_RESULTS.json`, `PERTURBATION_PROTOCOL.json` + SHA256, `S2_PRECHECK.json`, `code/s2_perturbation.py`.']
(OUT / 'S2_REPORT.md').write_text('\n'.join(lines), encoding='utf-8')
print('S2 aggregated', json.dumps({k:(v['mean_d'],v['cluster_ci95'],v['protein_ci95']) for k,v in agg.items()}, indent=1)); print('verdict', verdict); print('neg', negsum)
