"""RUN_REPRODUCE entry: verify manifest, replay the three historical families, write comparisons and optional histograms.
Exit 0 only if every comparison is within 1e-12 of the immutable reference."""
import csv, hashlib, json, sys, argparse, subprocess
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from replay_core import effects, bootstrap, rows, N_BOOT

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()

def verify(root):
    manifest = root / 'reproduction' / 'historical.sha256'
    items = [line.split('  ', 1) for line in manifest.read_text('utf8').splitlines()]
    bad = [name for digest, name in items
           if not (root / name).is_file() or sha(root / name) != digest]
    if not items:
        raise ValueError('Empty historical inventory')
    return len(items), bad


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--root', default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument('--out', default='')
    ap.add_argument('--plots', action='store_true', help='Also render diagnostic histograms with Matplotlib')
    a = ap.parse_args()
    if a.plots:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    root = Path(a.root).resolve()
    out = Path(a.out) if a.out else (root / 'reproduction' / 'output' / 'replay')
    out.mkdir(parents=True, exist_ok=True)
    checked, bad = verify(root)
    (out / 'manifest_verify.json').write_text(json.dumps(dict(checked=checked, bad=bad), indent=2), encoding='utf-8')
    if bad:
        print('MANIFEST_MISMATCH', bad[:10]); return 2
    val = effects(root)
    man = rows(root / 'data/manifests/FHS512_MANIFEST.csv')
    clusters = {r['sample_id']: r['cluster_id'] for r in man}
    prim = {r['family']: r for r in rows(root / 'data/reference/PRIMARY_RESULTS.csv')}
    comp = []
    figdir = out / 'figures'; figdir.mkdir(exist_ok=True)
    for fam in ('P1_FHS_fullAA_constant', 'P2_FHS_whole_shuffle', 'P3_recentPDB300_fullAA_constant'):
        vals = val[fam]
        est = bootstrap(vals, clusters if not fam.startswith('P3') else None)
        ref = np.asarray([float(r['estimate']) for r in rows(root / 'data/reference' / (fam + '_BOOTSTRAP.csv'))])
        lo, hi = np.quantile(est, [0.025, 0.975], method='linear')
        m = float(np.mean(list(vals.values())))
        ok = abs(m - float(prim[fam]['mean'])) <= 1e-12 and abs(float(lo) - float(prim[fam]['ci_low'])) <= 1e-12              and abs(float(hi) - float(prim[fam]['ci_high'])) <= 1e-12 and np.abs(est - ref).max() <= 1e-12
        comp.append(dict(family=fam, mean=m, ci_low=float(lo), ci_high=float(hi),
                         reference_mean=float(prim[fam]['mean']), reference_ci_low=float(prim[fam]['ci_low']),
                         reference_ci_high=float(prim[fam]['ci_high']), bootstrap_max_abs_diff=float(np.abs(est - ref).max()),
                         status='PASS' if ok else 'REPLAY_MISMATCH'))
        if a.plots:
            per = rows(root / 'data/reference' / (fam + '_PER_PROTEIN.csv'))
            v = np.asarray([float(r['mean_difference']) for r in per])
            plt.figure(figsize=(3.2, 2.4)); plt.hist(v, bins=60, color='#2166ac', alpha=0.8)
            plt.axvline(float(prim[fam]['mean']), color='black'); plt.axvline(0, color='gray', ls=':')
            plt.title(fam.replace('_', ' '), fontsize=7); plt.tight_layout()
            plt.savefig(figdir / (fam + '.png'), dpi=160); plt.close()
    with open(out / 'REPLAY_COMPARISON.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(comp[0].keys())); w.writeheader(); w.writerows(comp)
    (out / 'REPLAY_SUMMARY.json').write_text(json.dumps(comp, indent=2), encoding='utf-8')
    okall = all(r['status'] == 'PASS' for r in comp)
    print(json.dumps(dict(status='PASS' if okall else 'REPLAY_MISMATCH', comparisons=comp), indent=2))
    return 0 if okall else 3

if __name__ == '__main__':
    sys.exit(main())
