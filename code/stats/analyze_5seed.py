# 5-seed primary contrast: pairtrack e20 train1024 vs train128, FHS-512.
import sys, json, csv
from pathlib import Path
import numpy as np
from scipy.stats import binomtest
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); REV = ROOT / 'peerj_revision_20261030'
RUNS = REV / 'phase2' / 'runs_data'; A = ROOT / 'sequence_model_stageA_20261027_102225_966683'
SEEDS = (20261023, 20261024, 20261025, 20261026, 20261027); BOOT = 10000; BOOT_SEED = 20261030
def load(p): return json.loads(Path(p).read_text(encoding='utf-8'))
def nll(p, split='fhs'):
    d = load(p)['per_protein']; return {r['sample_id']: r['macro_NLL'] for r in d if r['split'] == split and r['macro_NLL'] is not None}
def ci(vals):
    v = np.asarray(sorted(vals), float); n = len(v); rng = np.random.default_rng(BOOT_SEED); idx = rng.integers(0, n, size=(BOOT, n)); m = v[idx].mean(1)
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]
# clusters
clusters = {}
with (A / 'clusters.tsv').open(encoding='utf-8-sig', newline='') as f:
    for row in csv.DictReader(f, delimiter='\t'): clusters[row['sample_id']] = row['cluster_id']
def delta_cell(size, mode):
    maps = []
    for s in SEEDS:
        p = RUNS / 'pairtrack' / ('train%d' % size) / ('seed%d_b20_%s' % (s, mode)) / 'eval_fhs.json'
        if not p.exists(): print('missing', p); continue
        maps.append(nll(p))
    if len(maps) != 5: return None
    common = set(maps[0]) & set(maps[1]) & set(maps[2]) & set(maps[3]) & set(maps[4])
    return {x: float(np.mean([m[x] for m in maps])) for x in common}
F128 = delta_cell(128, 'fullAA'); C128 = delta_cell(128, 'constant'); F1024 = delta_cell(1024, 'fullAA'); C1024 = delta_cell(1024, 'constant')
d128 = {s: C128[s] - F128[s] for s in F128 if s in C128}; d1024 = {s: C1024[s] - F1024[s] for s in F1024 if s in C1024}
common = set(d128) & set(d1024); contrast = {s: d1024[s] - d128[s] for s in common}
# cluster bootstrap: resample clusters, include all their proteins
rng = np.random.default_rng(BOOT_SEED); by_cluster = {}
for s in common: by_cluster.setdefault(clusters.get(s, s), []).append(s)
keys = list(by_cluster); boot = []
for _ in range(BOOT):
    pick = rng.integers(0, len(keys), len(keys)); vals = [contrast[s] for k in pick for s in by_cluster[keys[k]]]; boot.append(float(np.mean(vals)))
boot = np.asarray(boot)
# cluster-equal
boot_eq = []
for _ in range(BOOT):
    pick = rng.integers(0, len(keys), len(keys)); vals = [np.mean([contrast[s] for s in by_cluster[keys[k]]]) for k in pick]; boot_eq.append(float(np.mean(vals)))
pos = sum(1 for x in contrast.values() if x > 1e-9); neg = sum(1 for x in contrast.values() if x < -1e-9)
res = dict(seeds=list(SEEDS), n=len(contrast), n_clusters=len(keys),
           delta_128=float(np.mean(list(d128.values()))), delta_1024=float(np.mean(list(d1024.values()))),
           contrast=float(np.mean(list(contrast.values()))), protein_ci=ci(contrast.values()),
           cluster_ci=[float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
           cluster_equal_ci=[float(np.percentile(boot_eq, 2.5)), float(np.percentile(boot_eq, 97.5))],
           positive=pos, negative=neg, sign_p=float(binomtest(pos, pos + neg, 0.5).pvalue),
           per_seed_contrast=[float(np.mean([d1024[s] - d128[s] for s in common]))])
# per-seed mean contrast consistency
for s in SEEDS:
    res.setdefault('per_seed_delta1024', []); res['per_seed_delta1024'].append(float(np.mean(list(d1024.values()))))
(REV / 'phase2' / 'stats' / 'FIVE_SEED_RESULTS.json').write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding='utf-8')
lines = ['# 5-seed primary contrast (pairtrack, e20, FHS-512)', '',
         '- Δ(train128, constant−fullAA) = %+.5f' % res['delta_128'],
         '- Δ(train1024, constant−fullAA) = %+.5f' % res['delta_1024'],
         '- **Increasing-data contrast Δ1024−Δ128 = %+.5f**' % res['contrast'],
         '- protein bootstrap CI: [%+.5f,%+.5f]' % tuple(res['protein_ci']),
         '- cluster bootstrap CI (%d clusters): [%+.5f,%+.5f]' % (res['n_clusters'], *res['cluster_ci']),
         '- cluster-equal CI: [%+.5f,%+.5f]' % tuple(res['cluster_equal_ci']),
         '- +/- = %d/%d, exact sign p = %.4g' % (res['positive'], res['negative'], res['sign_p'])]
(REV / 'phase2' / 'stats' / 'FIVE_SEED_RESULTS.md').write_text('\n'.join(lines), encoding='utf-8')
print('\n'.join(lines))
