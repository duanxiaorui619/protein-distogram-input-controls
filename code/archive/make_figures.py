# Build v3 main figures and figure source data from frozen results.
import sys, json, csv
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); REV = ROOT / 'peerj_revision_20261030'; P2 = REV / 'phase2'
P3 = ROOT / 'peerj_revision_20261101' / 'phase3'; FIG = P3 / 'figures'; DATA = P3 / 'figure_data'; FIG.mkdir(parents=True, exist_ok=True); DATA.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'font.family': 'DejaVu Sans'})
def load(p): return json.loads(Path(p).read_text(encoding='utf-8'))
def save(fig, name):
    fig.tight_layout(); fig.savefig(FIG / (name + '.png'), dpi=300); fig.savefig(FIG / (name + '.pdf')); plt.close(fig)
# Figure 1 design schematic
fig, ax = plt.subplots(figsize=(7, 3.4)); ax.set_xlim(0, 10); ax.set_ylim(0, 5); ax.axis('off')
def box(x, y, w, h, txt, fc='#e8eef7'):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.06', fc=fc, ec='#4a4a4a', lw=0.8)); ax.text(x + w / 2, y + h / 2, txt, ha='center', va='center', wrap=True)
box(0.2, 3.2, 2.0, 1.2, 'Stage-A PDB chains\ncluster-disjoint'); box(0.2, 1.3, 2.0, 1.2, 'train128/256/512/1024\nnested training sets')
box(3.0, 3.2, 2.1, 1.2, 'dev66\nmodel selection only'); box(3.0, 1.3, 2.1, 1.2, 'FHS-512\nfrozen held-out (223 clusters)')
box(5.7, 3.2, 2.1, 1.2, 'external274\nsealed same-source'); box(5.7, 1.3, 2.1, 1.2, 'external_pdb_v1\n300 recent PDB chains')
box(8.2, 3.2, 1.5, 1.2, 'base model\n88,362'); box(8.2, 1.3, 1.5, 1.2, 'pair-track\n203,597')
ax.annotate('', xy=(8.15, 3.8), xytext=(6.9, 3.8), arrowprops=dict(arrowstyle='->', lw=.8)); ax.annotate('', xy=(8.15, 1.9), xytext=(6.9, 1.9), arrowprops=dict(arrowstyle='->', lw=.8))
ax.text(5.0, 0.35, 'Input controls: fullAA | constant | composition | position | shuffled | capacity-matched', ha='center', fontsize=8)
save(fig, 'Figure1_study_design')
# Figure 2 input controls
oc = load(P2 / 'ORDER_CONTROLS_RESULTS.json')['results']['e20']
names = ['pairtrack_fullAA', 'pairtrack_constant', 'comp', 'pos', 'shuffle_pairtrack', 'shuffle_base', 'base_fullAA', 'base_constant']
labels = ['pair fullAA', 'pair constant', 'composition', 'position', 'shuffled pair', 'shuffled base', 'base fullAA', 'base constant']
vals = [oc[n]['absolute']['mean'] for n in names]; errs = [[oc[n]['absolute']['mean'] - oc[n]['absolute']['ci95'][0] for n in names], [oc[n]['absolute']['ci95'][1] - oc[n]['absolute']['mean'] for n in names]]
fig, axs = plt.subplots(1, 2, figsize=(8.5, 3.0)); axs[0].barh(labels[::-1], vals[::-1], xerr=np.asarray(errs)[:, ::-1], color='#4c72b0'); axs[0].set_xlabel('FHS-512 macro NLL'); axs[0].set_title('Absolute NLL (train1024, e20)')
ck = ['comp_minus_fullAA_pairtrack', 'pos_minus_fullAA_pairtrack', 'shuffled_minus_fullAA_pairtrack', 'shuffled_minus_fullAA_base']
cl = ['comp − fullAA', 'pos − fullAA', 'shuffled pair − fullAA', 'shuffled base − fullAA']
cv = [oc[k]['mean'] for k in ck]; ci = [oc[k]['ci95'] for k in ck]
axs[1].axvline(0, color='k', lw=.8); axs[1].errorbar(cv, range(len(cv)), xerr=[[v - c[0] for v, c in zip(cv, ci)], [c[1] - v for v, c in zip(cv, ci)]], fmt='o', color='#c44e52'); axs[1].set_yticks(range(len(ck))); axs[1].set_yticklabels(cl); axs[1].set_xlabel('paired difference in NLL (95% CI)')
save(fig, 'Figure2_input_controls')
with (DATA / 'Figure2_input_controls.csv').open('w', encoding='utf-8', newline='') as f: w = csv.writer(f); w.writerow(['label', 'absolute_NLL', 'low', 'high']); [w.writerow([l, v, v - e0, v + e1]) for l, v, e0, e1 in zip(labels, vals, errs[0], errs[1])]
# Figure 3 data scaling + update match
ms = load(P2 / 'MODEL_SELECTION.json'); tab = {t['config']: t for t in ms['table']}
sizes = [128, 256, 512, 1024]; fig, axs = plt.subplots(1, 3, figsize=(9, 2.8))
for arch, col in (('base', '#4c72b0'), ('pairtrack', '#c44e52')):
    fa = [tab['%s_train%d_e20' % (arch, n)]['fhs_fullAA'] for n in sizes]; co = [tab['%s_train%d_e20' % (arch, n)]['fhs_constant'] for n in sizes]
    axs[0].plot(sizes, fa, 'o-', color=col, label=arch + ' fullAA'); axs[0].plot(sizes, co, 's--', color=col, alpha=.6, label=arch + ' constant')
axs[0].set_xscale('log', base=2); axs[0].set_xticks(sizes); axs[0].set_xticklabels(sizes); axs[0].set_xlabel('training proteins'); axs[0].set_ylabel('FHS macro NLL'); axs[0].legend(fontsize=6)
for arch, col in (('base', '#4c72b0'), ('pairtrack', '#c44e52')):
    d = [tab['%s_train%d_e20' % (arch, n)]['fhs_delta'] for n in sizes]; axs[1].plot(sizes, d, 'o-', color=col, label=arch)
axs[1].axhline(0, color='k', lw=.8); axs[1].set_xscale('log', base=2); axs[1].set_xticks(sizes); axs[1].set_xticklabels(sizes); axs[1].set_xlabel('training proteins'); axs[1].set_ylabel('Δ = constant − fullAA'); axs[1].legend(fontsize=7)
ub = load(P2 / 'UPDATE_MATCHED_BEST_RESULTS.json'); c1 = ub['contrasts']['pairtrack_fullAA_train128_e160_bestdev_minus_train1024_e20']; c2 = ub['contrasts']['pairtrack_fullAA_train128_e320_bestdev_minus_train1024_e40']
axs[2].axvline(0, color='k', lw=.8); axs[2].errorbar([0, 1], [c1['mean'], c2['mean']], yerr=[[c1['mean'] - c1['ci95'][0], c2['mean'] - c2['ci95'][0]], [c1['ci95'][1] - c1['mean'], c2['ci95'][1] - c2['mean']]], fmt='o', color='#55a868'); axs[2].set_xticks([0, 1]); axs[2].set_xticklabels(['128×160\nvs 1024×20', '128×320\nvs 1024×40']); axs[2].set_ylabel('train128 − train1024 (NLL)'); axs[2].set_title('update-matched, best-dev')
save(fig, 'Figure3_data_scale_update_matched')
# Figure 4 external forest
e274 = load(P2 / 'EXTERNAL_RESULTS.json')['configs']; ep = load(P2 / 'external_pdb/EXTERNAL_PDB_RESULTS.json')['configs']
items = [('external274 pair', e274['pairtrack_train1024_e20']['delta']['ext']), ('external274 base', e274['base_train1024_e20']['delta']['ext']), ('recent PDB pair', ep['pairtrack_train1024_e20']['delta']), ('recent PDB base', ep['base_train1024_e20']['delta'])]
fig, ax = plt.subplots(figsize=(5.2, 2.8)); ax.axvline(0, color='k', lw=.8)
for i, (l, d) in enumerate(items): ax.errorbar(d['mean'], i, xerr=[[d['mean'] - d['ci95'][0]], [d['ci95'][1] - d['mean']]], fmt='o', color='#4c72b0'); ax.text(d['ci95'][1] + .002, i, '%+.4f' % d['mean'], va='center', fontsize=7)
ax.set_yticks(range(len(items))); ax.set_yticklabels([x[0] for x in items]); ax.set_xlabel('Δ = constant − fullAA (95% CI)')
save(fig, 'Figure4_external_validation')
# Figure 5 bins + trajectory
b = load(P2 / 'bins/BIN_RESULTS.json')['results']['fhs512']; cd = load(P2 / 'bins/COMMON_DISCRETIZATION_RESULTS.json')['schemes']
fig, axs = plt.subplots(1, 2, figsize=(8, 2.8))
for epn, col in ((20, '#4c72b0'), (40, '#c44e52')):
    xs = []; ys = []; es = []
    for scheme in ('90', '36', '18'):
        cell = b.get(scheme, {}).get(str(epn), {})
        if cell.get('complete'):
            d = cell['delta']; xs.append(int(scheme)); ys.append(d['mean']); es.append([d['mean'] - d['ci'][0], d['ci'][1] - d['mean']])
    axs[0].errorbar(xs, ys, yerr=np.asarray(es).T, fmt='o-', color=col, label='e%d' % epn)
axs[0].axhline(0, color='k', lw=.8); axs[0].set_xticks([90, 36, 18]); axs[0].set_xlabel('target bins'); axs[0].set_ylabel('Δ (95% CI)'); axs[0].legend(fontsize=7)
for epn, col in ((20, '#4c72b0'), (40, '#c44e52')):
    xs = []; ys = []
    for scheme in ('90', '36', '18'):
        v = cd.get('%s_e%d' % (scheme, epn), {})
        if v.get('delta'): xs.append(int(scheme)); ys.append(v['delta']['mean'])
    axs[1].plot(xs, ys, 'o-', color=col, label='e%d' % epn)
axs[1].axhline(0, color='k', lw=.8); axs[1].set_xticks([90, 36, 18]); axs[1].set_xlabel('training target bins'); axs[1].set_ylabel('Δ on common grid'); axs[1].legend(fontsize=7)
save(fig, 'Figure5_bins_common_discretisation')
# trajectory
tr = P2 / 'trajectory' / 'pairtrack_train1024_e40_seed20261023_fullAA' / 'train_curve.json'
if tr.exists():
    cur = load(tr); fig, ax = plt.subplots(figsize=(5, 2.6)); ax.plot([c['epoch'] for c in cur], [c['dev_macro_NLL'] for c in cur], 'o-', color='#4c72b0'); ax.axvline(12, color='#c44e52', ls='--', label='best dev epoch 12'); ax.axvline(20, color='grey', ls=':', label='e20'); ax.axvline(40, color='grey', ls='-', label='e40'); ax.set_xlabel('epoch'); ax.set_ylabel('dev66 macro NLL'); ax.legend(fontsize=7); save(fig, 'Figure5b_trajectory')
# Figure 6 ablations
ab = load(P2 / 'ABLATION_RESULTS.json')['cells']; labels = ['pairtrack', 'matched no-block', 'no residual', 'no relpos', 'no aux']; keys = ['pairtrack_e20_fullAA', 'matched_noblock_e20_fullAA', 'noblock_small_e20_fullAA', 'norelpos_e20_fullAA', 'noaux_e20_fullAA']
vals = [ab[k]['mean'] for k in keys]; err = [[ab[k]['mean'] - ab[k]['ci95'][0] for k in keys], [ab[k]['ci95'][1] - ab[k]['mean'] for k in keys]]
fig, ax = plt.subplots(figsize=(5.2, 2.8)); ax.barh(labels[::-1], vals[::-1], xerr=np.asarray(err)[:, ::-1], color='#55a868'); ax.set_xlabel('FHS macro NLL (e20)'); save(fig, 'Figure6_architecture_controls')
# Figure 7 calibration + ESM/decoder context
cal = load(P3 / 'calibration/CALIBRATION_RESULTS.json'); fig, axs = plt.subplots(1, 3, figsize=(9, 2.7))
for mode, col in (('fullAA', '#4c72b0'), ('constant', '#c44e52')):
    r = cal['per_model'][mode]['contact_reliability']; c = np.asarray(r['counts']); pos = np.asarray(r['pos']); conf = (np.asarray(r['edges'])[:-1] + np.asarray(r['edges'])[1:]) / 2; acc = np.divide(pos, c, out=np.zeros_like(pos), where=c > 0)
    axs[0].plot(conf, acc, 'o-', color=col, label=mode)
axs[0].plot([0, 1], [0, 1], 'k--', lw=.8); axs[0].set_xlabel('contact confidence'); axs[0].set_ylabel('observed contact rate'); axs[0].legend(fontsize=6)
esm = load(P2 / 'esm_head/ESM_HEAD_RESULTS.json'); axs[1].bar(['ESM true', 'ESM shuffled'], [3.19157, 3.66254], color=['#4c72b0', '#c44e52']); axs[1].set_ylabel('FHS macro NLL'); axs[1].set_title('frozen ESM-2 head (e20)')
dec = load(P2 / 'decoder/DECODER_RESULTS.json'); axs[2].axvline(0, color='k', lw=.8); axs[2].errorbar([0.044], [0], xerr=[[0.044 - (-0.057)], [0.145 - 0.044]], fmt='o', color='#8172b2'); axs[2].set_yticks([0]); axs[2].set_yticklabels(['pair-track\nfullAA − constant']); axs[2].set_xlabel('RMSD difference (Å, 95% CI)')
save(fig, 'Figure7_calibration_esm_decoder')
print('figures written')
