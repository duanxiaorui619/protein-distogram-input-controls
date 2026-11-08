"""RUN_REPRODUCE entry: verify manifest, replay the three saved families, write comparisons and figures.
Exit 0 only if every comparison is within 1e-12 of the immutable reference."""
import csv, hashlib, json, sys, argparse, subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent))
from replay_core import effects, bootstrap, rows, N_BOOT

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()

def verify(root):
    man = root / 'PACKET_MANIFEST.csv'
    bad = []
    for r in rows(man):
        p = root / r['rel_path']
        if not p.exists() or p.stat().st_size != int(r['bytes']) or sha(p) != r['sha256']:
            bad.append(r['rel_path'])
    return bad

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--root', default=str(Path(__file__).resolve().parent.parent))
    ap.add_argument('--out', default='')
    a = ap.parse_args(); root = Path(a.root).resolve()
    out = Path(a.out) if a.out else (root / '09_reproduction' / 'cleanroom_run')
    out.mkdir(parents=True, exist_ok=True)
    bad = verify(root)
    (out / 'manifest_verify.json').write_text(json.dumps(dict(checked=len(rows(root / 'PACKET_MANIFEST.csv')), bad=bad), indent=2), encoding='utf-8')
    if bad:
        print('MANIFEST_MISMATCH', bad[:10]); return 2
    val = effects(root)
    man = rows(root / '04_data/manifests/FHS512_MANIFEST.csv')
    clusters = {r['sample_id']: r['cluster_id'] for r in man}
    prim = {r['family']: r for r in rows(root / '04_data/reference/PRIMARY_RESULTS.csv')}
    comp = []
    figdir = out / 'figures'; figdir.mkdir(exist_ok=True)
    for fam in ('P1_FHS_fullAA_constant', 'P2_FHS_whole_shuffle', 'P3_recentPDB300_fullAA_constant'):
        vals = val[fam]
        est = bootstrap(vals, clusters if not fam.startswith('P3') else None)
        ref = np.asarray([float(r['estimate']) for r in rows(root / '04_data/reference' / (fam + '_BOOTSTRAP.csv'))])
        lo, hi = np.quantile(est, [0.025, 0.975], method='linear')
        m = float(np.mean(list(vals.values())))
        ok = abs(m - float(prim[fam]['mean'])) <= 1e-12 and abs(float(lo) - float(prim[fam]['ci_low'])) <= 1e-12              and abs(float(hi) - float(prim[fam]['ci_high'])) <= 1e-12 and np.abs(est - ref).max() <= 1e-12
        comp.append(dict(family=fam, mean=m, ci_low=float(lo), ci_high=float(hi),
                         reference_mean=float(prim[fam]['mean']), reference_ci_low=float(prim[fam]['ci_low']),
                         reference_ci_high=float(prim[fam]['ci_high']), bootstrap_max_abs_diff=float(np.abs(est - ref).max()),
                         status='PASS' if ok else 'REPLAY_MISMATCH'))
        # figure 1 panel data + Figure2 data are saved reference CSV; write a compact generated fig
        per = rows(root / '04_data/reference' / (fam + '_PER_PROTEIN.csv'))
        v = np.asarray([float(r['mean_difference']) for r in per])
        plt.figure(figsize=(3.2, 2.4)); plt.hist(v, bins=60, color='#2166ac', alpha=0.8)
        plt.axvline(float(prim[fam]['mean']), color='black'); plt.axvline(0, color='gray', ls=':')
        plt.title(fam.replace('_', ' '), fontsize=7); plt.tight_layout()
        plt.savefig(figdir / (fam + '.png'), dpi=160); plt.close()
    (out / 'REPLAY_COMPARISON.csv').write_text('')
    with open(out / 'REPLAY_COMPARISON.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(comp[0].keys())); w.writeheader(); w.writerows(comp)
    (out / 'REPLAY_SUMMARY.json').write_text(json.dumps(comp, indent=2), encoding='utf-8')
    okall = all(r['status'] == 'PASS' for r in comp)
    print(json.dumps(dict(status='PASS' if okall else 'REPLAY_MISMATCH', comparisons=comp), indent=2))
    return 0 if okall else 3

if __name__ == '__main__':
    sys.exit(main())
