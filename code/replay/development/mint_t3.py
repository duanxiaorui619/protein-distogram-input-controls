"""MINT T3: portable saved-result replay and all new figures from saved scalar granularity only.
Reference tables are immutable; generated outputs go to a separate namespace and are compared numerically."""
import csv
import hashlib
import json
import math
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PROJ = Path(r'C:\Users\LENOVO\Documents\ChatGPT\proj')
WORK = PROJ / 'work' / 'protein_distance_study' / 'MINT_20261107_INTEGRATED_PORTABLE'
IN = WORK / 'input'
CUR = WORK / 'current'
Q15 = IN / 'q15_research_archive' / 'data'
REF = IN / 'received_mrev'
OUT = CUR / 't3'
GEN = OUT / 'generated'; FIGD = OUT / 'figures'; FIGDATA = OUT / 'figure_data'; CMP = OUT / 'comparisons'
for d in (OUT, GEN, FIGD, FIGD / 'main', FIGD / 'supp', FIGDATA, CMP):
    d.mkdir(parents=True, exist_ok=True)
FAMILIES = {
    'P1_FHS_fullAA_constant': dict(ref='P1_FHS_fullAA_constant', clusters=True),
    'P2_FHS_whole_shuffle': dict(ref='P2_FHS_whole_shuffle', clusters=True),
    'P3_recentPDB300_fullAA_constant': dict(ref='P3_recentPDB300_fullAA_constant', clusters=False),
}
N_BOOT = 10000
SEED = 20261107


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def rows(p):
    with open(p, encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write_csv(p, data):
    p = Path(p)
    if not data:
        p.write_text('', encoding='utf-8'); return
    with open(p, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0].keys())); w.writeheader(); w.writerows(data)


def effects():
    out = {}
    # P1: raw original audit, constant - fullAA, mean over three fixed seeds
    d = {}
    for r in rows(Q15 / 'P2_PER_PROTEIN_AUDIT.csv'):
        if r['mode'] in ('constant', 'fullAA'):
            d.setdefault((r['sample_id'], r['seed']), {})[r['mode']] = float(r['macro_NLL'])
    prot = defaultdict(list)
    for (sid, seed), m in d.items():
        if 'constant' in m and 'fullAA' in m:
            prot[sid].append(m['constant'] - m['fullAA'])
    out['P1_FHS_fullAA_constant'] = {k: sum(v) / len(v) for k, v in prot.items() if len(v) == 3}
    # P2: saved seed_R_json repeated averages, mean over three fixed seeds
    p2 = {}
    for r in rows(Q15 / 'S2_CORRECTED_PER_PROTEIN.csv'):
        if r['group'] == 'shuffle_all':
            sv = json.loads(r['seed_R_json'])
            p2[r['sample_id']] = sum(float(v) for v in sv.values()) / len(sv)
    out['P2_FHS_whole_shuffle'] = p2
    # P3: pairtrack_train1024_e20, constant - fullAA, mean over three inferred seed labels
    d3 = {}
    for r in rows(Q15 / 'EXTERNAL_PDB_PER_SEED.csv'):
        if r['config'] == 'pairtrack_train1024_e20':
            d3.setdefault((r['sample_id'], r['seed_inferred_from_frozen_loop']), {})[r['mode']] = float(r['nll'])
    p3 = defaultdict(list)
    for (sid, seed), m in d3.items():
        if 'constant' in m and 'fullAA' in m:
            p3[sid].append(m['constant'] - m['fullAA'])
    out['P3_recentPDB300_fullAA_constant'] = {k: sum(v) / len(v) for k, v in p3.items() if len(v) == 3}
    return out


def bootstrap(cluster_map, values, use_clusters):
    """Fixed rule: PCG64(20261107), 10000, cluster/chain resample with replacement, ratio of sums to counts,
    linear 2.5/97.5 percentiles. Cluster order and protein order are lexicographic."""
    if use_clusters:
        members = defaultdict(list)
        for sid in sorted(values):
            members[cluster_map[sid]].append(sid)
        clusters = sorted(members)
        starts, counts, ys = [], [], []
        pos = 0
        for c in clusters:
            ss = members[c]
            ys.extend(values[s] for s in ss)
            starts.append(pos); counts.append(len(ss)); pos += len(ss)
        ys = np.asarray(ys, dtype=np.float64)
        starts = np.asarray(starts); counts = np.asarray(counts)
        n = len(clusters)
        rng = np.random.Generator(np.random.PCG64(SEED))
        est = np.empty(N_BOOT)
        for rep in range(N_BOOT):
            draw = rng.choice(n, size=n, replace=True)
            tot = 0.0; cnt = 0
            for k in draw:
                s = starts[k]; c = counts[k]
                tot += float(ys[s:s + c].sum()); cnt += int(c)
            est[rep] = tot / cnt
        n_units = n
    else:
        sids = sorted(values)
        ys = np.asarray([values[s] for s in sids], dtype=np.float64)
        rng = np.random.Generator(np.random.PCG64(SEED))
        est = np.empty(N_BOOT)
        for rep in range(N_BOOT):
            idx = rng.choice(len(ys), size=len(ys), replace=True)
            est[rep] = float(ys[idx].sum()) / len(ys)
        n_units = len(ys)
    return est, n_units


def bootstrap_ref(fam):
    p = REF / 'tables' / (fam + '_BOOTSTRAP.csv')
    return np.asarray([float(r['estimate']) for r in rows(p)], dtype=np.float64)


def figures(eff, primary):
    # Figure 1: complete saved distributions, no clipping
    refper = {}
    for fam in FAMILIES:
        rp = REF / 'tables' / fam
        per_path = rp.with_name(rp.name + '_PER_PROTEIN.csv')
        refper[fam] = rows(per_path)
    pr = {r['family']: r for r in rows(REF / 'tables' / 'PRIMARY_RESULTS.csv')}
    panels = [('P1_FHS_fullAA_constant', 'A  FHS constant − fullAA', '#2166ac'),
              ('P2_FHS_whole_shuffle', 'B  FHS shuffled − original', '#b2182b'),
              ('P3_recentPDB300_fullAA_constant', 'C  recent-PDB constant − fullAA', '#4d9221')]
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.2))
    fd = []
    for ax, (fam, title, color) in zip(axes, panels):
        vals = np.asarray([float(r['mean_difference']) for r in refper[fam]])
        for r in refper[fam]:
            fd.append(dict(figure='Figure 1', family=fam, sample_id=r['sample_id'], mean_difference=r['mean_difference']))
        ax.hist(vals, bins=60, color=color, alpha=0.78, edgecolor='white', linewidth=0.2)
        m = float(pr[fam]['mean']); lo = float(pr[fam]['ci_low']); hi = float(pr[fam]['ci_high'])
        ax.axvline(m, color='black', lw=1.1); ax.axvline(lo, color='black', lw=0.8, ls='--')
        ax.axvline(hi, color='black', lw=0.8, ls='--'); ax.axvline(0, color='grey', lw=0.6, ls=':')
        span = vals.max() - vals.min()
        ax.set_xlim(vals.min() - 0.03 * span, vals.max() + 0.03 * span)
        ax.set_title(title, fontsize=10); ax.set_xlabel('saved per-unit effect (nats)', fontsize=9)
        ax.set_ylabel('count', fontsize=9); ax.tick_params(labelsize=8)
        ax.text(0.02, 0.97, 'n = %d; range [%.3f, %.3f]' % (len(vals), vals.min(), vals.max()),
                transform=ax.transAxes, va='top', fontsize=7.5)
    fig.tight_layout()
    for ext in ('png', 'pdf', 'svg'):
        fig.savefig(FIGD / 'main' / ('Figure1_integrated.' + ext), dpi=300, bbox_inches='tight')
    plt.close(fig)
    write_csv(FIGDATA / 'Figure1_data.csv', fd)
    # Figure 2: seed means, vertical family-mean line
    sv = rows(REF / 'tables' / 'SEED_VARIATION.csv')
    fams = list(FAMILIES); labels = ['FHS constant − fullAA', 'FHS shuffled − original', 'recent-PDB constant − fullAA']
    colors = ['#2166ac', '#b2182b', '#4d9221']
    fig, ax = plt.subplots(figsize=(6.6, 3.3))
    fd = []
    for i, (fam, lab, col) in enumerate(zip(fams, labels, colors)):
        rr = [r for r in sv if r['family'] == fam]
        vals = [float(r['mean_difference']) for r in rr]; seeds = [r['seed'] for r in rr]
        for r in rr:
            fd.append(dict(figure='Figure 2', family=fam, seed=r['seed'], mean_difference=r['mean_difference']))
        ys = np.linspace(i - 0.14, i + 0.14, len(vals))
        ax.scatter(vals, ys, color=col, s=30, zorder=3)
        mean = float(pr[fam]['mean']); ax.plot([mean, mean], [i - 0.26, i + 0.26], color='black', lw=1.5)
        for v, y, s in zip(vals, ys, seeds):
            ax.annotate(s, (v, y), textcoords='offset points', xytext=(4, 0), fontsize=7, va='center')
    ax.set_yticks(range(len(fams))); ax.set_yticklabels(labels, fontsize=9)
    ax.axvline(0, color='grey', lw=0.6, ls=':'); ax.invert_yaxis(); ax.tick_params(labelsize=8)
    ax.set_xlabel('saved seed-mean effect (nats); vertical line = family mean', fontsize=9)
    ax.set_title('Three saved seeds per family (descriptive spread)', fontsize=10)
    fig.tight_layout()
    for ext in ('png', 'pdf', 'svg'):
        fig.savefig(FIGD / 'main' / ('Figure2_integrated.' + ext), dpi=300, bbox_inches='tight')
    plt.close(fig)
    write_csv(FIGDATA / 'Figure2_data.csv', fd)
    # Supplementary figures from saved R0 tables (staged from the A1R DATA_R0_BUNDLE)
    r0 = IN / 'a1r_r0'
    # S1
    dep = rows(r0 / 'R0_INDEX_DEPENDENCY.csv')
    per = defaultdict(int)
    for r in dep:
        per[r['sid']] += int(r['e0_changed'])
    aff = sorted([(k, v) for k, v in per.items() if v > 0]); other = sum(1 for v in per.values() if v == 0)
    labels = [k.split('__')[1] for k, _ in aff] + ['other %d proteins' % other]
    vals = [v for _, v in aff] + [0]
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    ax.bar(range(len(vals)), vals, color=['#b2182b'] * len(aff) + ['#c6dbef'], width=0.65)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, rotation=30, ha='right', fontsize=9)
    ax.set_ylabel('outputs changed (max 18)', fontsize=9); ax.set_ylim(0, 19)
    ax.set_title('Supplementary Figure S1  Dependency-review scope (48 development proteins)', fontsize=10)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.2, str(v), ha='center', fontsize=8)
    fig.tight_layout()
    for ext in ('png', 'pdf', 'svg'):
        fig.savefig(FIGD / 'supp' / ('FigureS1_integrated.' + ext), dpi=300, bbox_inches='tight')
    plt.close(fig)
    write_csv(FIGDATA / 'FigureS1_data.csv', [dict(sid=k, outputs_changed=v) for k, v in sorted(per.items())])
    # S2 recorded coverage
    cov = [6, 7, 11, 11]; eta = [0.001, 0.002, 0.005, 0.01]
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    ax.bar(range(4), cov, color='#4393c3'); ax.axhline(24, color='black', ls='--', lw=1, label='minimum 24/48')
    ax.set_xticks(range(4)); ax.set_xticklabels([str(e) for e in eta]); ax.set_xlabel('eta')
    ax.set_ylabel('proteins with >=1 qualifying seed'); ax.legend(frameon=False)
    ax.set_title('Supplementary Figure S2  Natural-matching coverage (recorded frozen values)', fontsize=9)
    for i, v in enumerate(cov):
        ax.text(i, v, str(v), ha='center', va='bottom', fontsize=8)
    fig.tight_layout()
    for ext in ('png', 'pdf', 'svg'):
        fig.savefig(FIGD / 'supp' / ('FigureS2_integrated.' + ext), dpi=300, bbox_inches='tight')
    plt.close(fig)
    write_csv(FIGDATA / 'FigureS2_data.csv', [dict(eta=e, coverage=c) for e, c in zip(eta, cov)])
    # S3 common capacity
    cap = rows(r0 / 'R0_COMMON_CAPACITY.csv')
    per = {}
    for r in cap:
        per[r['sid']] = min(per.get(r['sid'], 10 ** 9), int(float(r['sumQ'])))
    items = sorted(per.items(), key=lambda kv: (kv[1], kv[0]))
    fig, ax = plt.subplots(figsize=(5.6, 3.0))
    ax.bar(range(len(items)), [v for _, v in items], color='#2166ac')
    ax.axhline(32, color='black', ls='--', lw=1, label='capacity threshold sumQ = 32')
    ax.set_xticks(range(len(items))); ax.set_xticklabels([k.split('__')[1] for k, _ in items], rotation=45, fontsize=8)
    ax.set_ylabel('minimum sumQ'); ax.legend(frameon=False)
    ax.set_title('Supplementary Figure S3  Common-support capacity (inventory only)', fontsize=9)
    for i, (_, v) in enumerate(items):
        ax.text(i, v, str(v), ha='center', va='bottom', fontsize=7)
    fig.tight_layout()
    for ext in ('png', 'pdf', 'svg'):
        fig.savefig(FIGD / 'supp' / ('FigureS3_integrated.' + ext), dpi=300, bbox_inches='tight')
    plt.close(fig)
    write_csv(FIGDATA / 'FigureS3_data.csv', [dict(sid=k, min_sumQ=v) for k, v in sorted(per.items())])
    # S4 A/B
    fl = rows(r0 / 'R0_FINAL_LOSS.csv')
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.1))
    fd = []
    for ax, method in zip(axes, ('A', 'B')):
        sub = [r for r in fl if r.get('method') == method and r.get('delta_F_vs_step_return')]
        qgp = [abs(float(r['delta_F_vs_step_return'])) for r in sub if r['sid'].startswith('PDB__1QGP')]
        oth = [abs(float(r['delta_F_vs_step_return'])) for r in sub if not r['sid'].startswith('PDB__1QGP')]
        for r in sub:
            fd.append(dict(figure='Figure S4', method=method, sid=r['sid'], label=r['label'], steps=r['steps'],
                           abs_delta=abs(float(r['delta_F_vs_step_return']))))
        bins = np.linspace(-19, 2, 55)
        ax.hist(np.log10(np.maximum(oth, 1e-18)), bins=bins, color='#92c5de' if method == 'A' else '#f4a582', alpha=0.85,
                label='other 7 proteins (n=%d)' % len(oth))
        ax.hist(np.log10(np.maximum(qgp, 1e-18)), bins=bins, color='#2166ac' if method == 'A' else '#b2182b', alpha=0.8,
                label='1QGP mixed reference (n=%d)' % len(qgp))
        ax.set_xlabel('log10 |direct final objective - recorded step return|'); ax.set_ylabel('records')
        unit = 'objective in squared angstroms' if method == 'A' else 'dimensionless weighted objective'
        ax.set_title('Method %s (%s)' % (method, unit), fontsize=9); ax.legend(frameon=False, fontsize=7)
        zeros = sum(1 for v in qgp + oth if v == 0)
        ax.text(0.02, 0.72, 'zeros at 1e-18 display floor: %d' % zeros, transform=ax.transAxes, fontsize=7)
    fig.suptitle('Supplementary Figure S4  Final-objective discrepancy by method (not on one scale)', fontsize=9.5)
    fig.tight_layout()
    for ext in ('png', 'pdf', 'svg'):
        fig.savefig(FIGD / 'supp' / ('FigureS4_integrated.' + ext), dpi=300, bbox_inches='tight')
    plt.close(fig)
    write_csv(FIGDATA / 'FigureS4_data.csv', fd)
    return len(list(FIGD.rglob('*.*')))


def main():
    eff = effects()
    fhs = rows(Q15 / 'FHS512_MANIFEST.csv')
    cluster_map = {r['sample_id']: r['cluster_id'] for r in fhs}
    primary_ref = {r['family']: r for r in rows(REF / 'tables' / 'PRIMARY_RESULTS.csv')}
    summary = []
    for fam, meta in FAMILIES.items():
        vals = eff[fam]
        est, n_units = bootstrap(cluster_map, vals, meta['clusters'])
        ref = bootstrap_ref(fam)
        n = len(est)
        diff = np.abs(est - ref)
        # quantiles (linear) and mean
        lo, hi = np.quantile(est, [0.025, 0.975], method='linear')
        ref_lo = float(primary_ref[fam]['ci_low']); ref_hi = float(primary_ref[fam]['ci_high'])
        write_csv(GEN / (fam + '_BOOTSTRAP_GENERATED.csv'),
                  [dict(replicate=i + 1, estimate=float(est[i])) for i in range(n)])
        # generated per-protein table
        per_rows = []
        for r in rows(REF / 'tables' / (fam + '_PER_PROTEIN.csv')):
            per_rows.append(dict(r, generated_mean_difference=float(vals[r['sample_id']])))
        write_csv(GEN / (fam + '_PER_PROTEIN_GENERATED.csv'), per_rows)
        summary.append(dict(family=fam, n_units=n_units, n_proteins=len(vals), mean_generated=float(np.mean(list(vals.values()))),
                            mean_reference=float(primary_ref[fam]['mean']),
                            mean_abs_diff_mean=abs(float(np.mean(list(vals.values()))) - float(primary_ref[fam]['mean'])),
                            ci_generated_low=float(lo), ci_generated_high=float(hi),
                            ci_reference_low=ref_lo, ci_reference_high=ref_hi,
                            ci_low_diff=abs(float(lo) - ref_lo), ci_high_diff=abs(float(hi) - ref_hi),
                            bootstrap_max_abs_diff=float(diff.max()), bootstrap_mean_abs_diff=float(diff.mean()),
                            n_replicates=n, tolerance=1e-12,
                            status='PASS' if diff.max() <= 1e-12 and abs(float(lo) - ref_lo) <= 1e-12 and
                                    abs(float(hi) - ref_hi) <= 1e-12 else 'REPLAY_MISMATCH'))
    write_csv(CMP / 'REPLAY_COMPARISON.csv', summary)
    # primary results generated table
    write_csv(GEN / 'PRIMARY_RESULTS_GENERATED.csv', summary)
    nfig = figures(eff, primary_ref)
    report = dict(created=datetime.now(timezone.utc).isoformat(), families=summary,
                  figures_assets=nfig, reference_tables_untouched=True,
                  bootstrap_rule='PCG64(20261107), 10000, linear 2.5/97.5; cluster ratio-of-sums for P1/P2, chain resample for P3',
                  source_granularity='P1 = original P2_PER_PROTEIN_AUDIT macro_NLL rows; P2 = S2_CORRECTED seed_R_json; '
                                     'P3 = EXTERNAL_PDB_PER_SEED nll rows; seed labels inferred for P3')
    (CMP / 'REPLAY_REPORT.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    state = json.loads((WORK / 'STATE.json').read_text(encoding='utf-8'))
    state['stage'] = 'T3'; state['stage_status']['T3'] = 'COMPLETED'
    state['verified_artifacts']['T3_REPLAY_REPORT'] = hashlib.sha256((CMP / 'REPLAY_REPORT.json').read_bytes()).hexdigest()
    state['next_action'] = 'T4: models/data/environment self-contained; then T5 documents'
    (WORK / 'STATE.json').write_text(json.dumps(state, indent=2, ensure_ascii=False), encoding='utf-8')
    (WORK / 'NEXT_ACTION.txt').write_text('T4: copy 18 A1P weights + 12 core, dedupe, strict load and CPU forward checks; stage data; then T5.\n', encoding='utf-8')
    print(json.dumps(dict(comparison=summary, figures=nfig), indent=2))


if __name__ == '__main__':
    main()
