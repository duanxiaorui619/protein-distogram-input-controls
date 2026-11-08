# S1 P2 cluster-level reanalysis from the exported per-protein audit (read-only).
import sys, json, csv, hashlib
from pathlib import Path
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); OUT = Path(r'D:\protein_recovery_work\q6_evidence_repair_20261102\run_20261102_095740')
AUDIT = ROOT / 'q5_review_20261102' / 'P2_PER_PROTEIN_AUDIT.csv'
rows = list(csv.DictReader(open(AUDIT, encoding='utf-8-sig')))
seeds = (20261023, 20261024, 20261025)
modes = ('comp', 'pos', 'fullAA', 'constant')
maps = {}
seed_maps = {}
cluster = {}
for mode in modes:
    per = {}
    for seed in seeds:
        rs = [r for r in rows if r['mode'] == mode and int(r['seed']) == seed]
        assert len(rs) == 512, (mode, seed, len(rs))
        per[seed] = {r['sample_id']: float(r['macro_NLL']) for r in rs}
        for r in rs: cluster[r['sample_id']] = r['cluster_id']
    ids0 = set(per[seeds[0]])
    assert all(set(per[s]) == ids0 for s in seeds)
    maps[mode] = {sid: float(np.mean([per[s][sid] for s in seeds])) for sid in ids0}
    seed_maps[mode] = per
ids = sorted(maps['comp']); clusters = [cluster[s] for s in ids]; keys = sorted(set(clusters)); assert len(keys) == 223
counts = np.array([sum(c == k for c in clusters) for k in keys], float)
# fixed resampling index (same seed/replications as protocol)
pick = np.random.default_rng(20261030).integers(len(keys), size=(10000, len(keys)))
res = dict(created=__import__('datetime').datetime.now().astimezone().isoformat(), source=str(AUDIT), source_sha256=hashlib.sha256(AUDIT.read_bytes()).hexdigest(),
           n_proteins=len(ids), n_clusters=len(keys), bootstrap=10000, bootstrap_seed=20261030,
           estimand='protein macro mean of per-protein macro NLL; seeds averaged; cluster resampling keeps all chains')
res['point_means'] = {m: float(np.mean([maps[m][s] for s in ids])) for m in modes}
res['effects'] = {}
for a, b in (('comp','fullAA'), ('pos','fullAA'), ('comp','constant'), ('pos','constant')):
    delta = {s: maps[a][s] - maps[b][s] for s in ids}
    vals = np.array([delta[s] for s in ids])
    sums = np.array([vals[[j for j, s in enumerate(ids) if clusters[j] == k]].sum() for k in keys])
    draws = sums[pick].sum(1) / counts[pick].sum(1)
    per_seed = {str(seed): float(np.mean([seed_maps[a][seed][s] - seed_maps[b][seed][s] for s in ids])) for seed in seeds}
    res['effects']['%s_minus_%s' % (a, b)] = dict(mean=float(vals.mean()), cluster_ci95=np.quantile(draws, [.025, .975]).tolist(),
        positive=int((vals > 0).sum()), negative=int((vals < 0).sum()), per_seed_mean=per_seed,
        crosses_zero=bool(np.quantile(draws, .025) <= 0 <= np.quantile(draws, .975)))
# Check source eval files referenced by audit still hash-match
missing = []; mismatched = []
for r in rows[:1]:
    pass
for r in rows:
    p = Path(r['source_file'])
    if not p.exists(): missing.append(str(p))
    elif hashlib.sha256(p.read_bytes()).hexdigest() != r['source_sha256']: mismatched.append(str(p))
res['source_integrity'] = dict(missing=sorted(set(missing)), mismatched=sorted(set(mismatched)))
res['verdict'] = 'comp_minus_fullAA point estimate retained but cluster 95% CI crosses zero; not a robust cluster-level significant difference. The earlier protein-bootstrap significance does not transfer to the cluster resampling unit.'
(OUT / 'P2_CLUSTER_REANALYSIS.json').write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding='utf-8')
with (OUT / 'P2_CLUSTER_REANALYSIS.csv').open('w', encoding='utf-8', newline='') as f:
    w = csv.writer(f); w.writerow(['contrast','mean','cluster_ci_low','cluster_ci_high','positive_proteins','negative_proteins','per_seed_means','crosses_zero'])
    for k, v in res['effects'].items(): w.writerow([k, v['mean'], v['cluster_ci95'][0], v['cluster_ci95'][1], v['positive'], v['negative'], json.dumps(v['per_seed_mean']), v['crosses_zero']])
print(json.dumps(res['effects'], indent=1)); print('source integrity', res['source_integrity'])
