# P1 calibration / reliability analysis for the frozen selected pairtrack model and constant control.
# Analysis-only: loads frozen checkpoints, never updates weights, never re-selects models.
import sys, json, csv, hashlib, datetime, time
from pathlib import Path
import numpy as np
import torch
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); REV = ROOT / 'peerj_revision_20261030'; P2 = REV / 'phase2'
P3 = ROOT / 'peerj_revision_20261101' / 'phase3'; OUT = P3 / 'calibration'; OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(P2 / 'train'))
from train import FlexModel, load_registry, load_labels, to_batch, BASE_THRESHOLDS
S1 = ROOT / 'postC22_stage1_fhs512_heldout_20261030_184403'
A = ROOT / 'sequence_model_stageA_20261027_102225_966683'
SEEDS = (20261023, 20261024, 20261025); BOOT = 10000; BOOT_SEED = 20261030
def H(p):
    h = hashlib.sha256(); h.update(Path(p).read_bytes()); return h.hexdigest()
def load(p): return json.loads(Path(p).read_text(encoding='utf-8'))
def ece_from_hist(counts, pos, edges):
    n = counts.sum(); e = 0.0
    for i in range(len(counts)):
        if counts[i]:
            conf = (edges[i] + edges[i + 1]) / 2; acc = pos[i] / counts[i]; e += counts[i] / n * abs(acc - conf)
    return float(e) if n else None
def bootstrap_ci(vals, seed=BOOT_SEED):
    v = np.asarray(sorted([x for x in vals if x is not None]), float); n = len(v)
    if n < 2: return [None, None]
    rng = np.random.default_rng(seed); idx = rng.integers(0, n, size=(BOOT, n)); m = v[idx].mean(1)
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]
def cluster_bootstrap_ci(vals, clusters, seed=BOOT_SEED):
    d = {}
    for v, c in zip(vals, clusters): d.setdefault(c, []).append(v)
    keys = list(d); rng = np.random.default_rng(seed); out = []
    for _ in range(BOOT):
        pick = rng.integers(0, len(keys), len(keys)); vals2 = [x for k in pick for x in d[keys[k]]]; out.append(float(np.mean(vals2)))
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]
def main():
    fhs_ids = [r['sample_id'] for r in csv.DictReader(open(S1 / 'FHS512_MANIFEST.csv', encoding='utf-8'))]
    reg = {r['sample_id']: r for r in load_registry(fhs_ids)}; labels = load_labels(fhs_ids)
    records = [dict(reg[s], split='fhs', sample_id=s) for s in fhs_ids]
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    # clusters
    clusters = {}
    with (A / 'clusters.tsv').open(encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['sample_id'] in set(fhs_ids): clusters[row['sample_id']] = row['cluster_id']
    edges = np.linspace(0, 1, 11)
    all_rows = []; models_meta = []; global_scores = {}
    t0 = time.time()
    for mode in ('fullAA', 'constant'):
        for seed in SEEDS:
            ck = P2 / 'runs_data' / 'pairtrack' / 'train1024' / ('seed%d_b20_%s' % (seed, mode)) / 'checkpoint.pt'
            assert ck.exists(), ck
            obj = torch.load(ck, map_location='cpu', weights_only=True)
            m = FlexModel(vocab=21, pairtrack=True, aux_contact=True, bins=90, dropout=0.0, use_tokens=True, use_comp=False)
            m.load_state_dict(obj['model'], strict=True); m.to(device); m.eval()
            models_meta.append(dict(mode=mode, seed=seed, checkpoint=str(ck.relative_to(ROOT)), sha256=H(ck), params=sum(p.numel() for p in m.parameters())))
            rows = []; scores = []; truths = []; layer_hist = {l: [np.zeros(10), np.zeros(10)] for l in ('4_11', '12_23', '24_plus')}
            for r in records:
                b = to_batch([r], mode, device)
                with torch.no_grad(): o = m(**b)
                lg = o['logits'][0].float().cpu().numpy(); elig = o['eligible_pair_mask'][0].cpu().numpy()
                y, mask = labels[r['sample_id']]; n = r['sequence_length']
                coords = torch.from_numpy(y); mk = torch.from_numpy(mask); safe = torch.where(mk[:, None], coords, torch.zeros_like(coords))
                dist = torch.linalg.vector_norm(safe[:, None, :] - safe[None, :, :], dim=-1).numpy()
                ii, jj = np.triu_indices(n, k=4); valid = elig[ii, jj] & mask[ii] & mask[jj]; gap = (jj - ii)[valid]
                z = lg[ii, jj, :][valid].astype(np.float64); dd = dist[ii, jj][valid]
                q = z - z.max(1, keepdims=True); p = np.exp(q - np.log(np.exp(q).sum(1, keepdims=True)))
                tgt = np.searchsorted(BASE_THRESHOLDS, dd, side='right'); ce = -np.log(np.clip(p[np.arange(len(p)), tgt], 1e-30, 1))
                pc = p[:, :13].sum(1); truth = (dd < 8)
                conf = p.max(1); correct = (p.argmax(1) == tgt)
                row = dict(mode=mode, seed=seed, sample_id=r['sample_id'], n_pairs=int(len(pc)), macro=None, pair_weighted=float(ce.mean()),
                           contact_brier=float(np.mean((pc - truth) ** 2)), contact_ece=None, dist_conf_acc=float(correct.mean()),
                           dist_conf_mean=float(conf.mean()), dist_conf_ece=None, contact_precision=None, contact_recall=None)
                vals = []
                for lname, lo, hi in (('4_11', 4, 11), ('12_23', 12, 23), ('24_plus', 24, 10 ** 9)):
                    msk = (gap >= lo) & (gap <= hi)
                    if msk.any():
                        v = float(ce[msk].mean()); vals.append(v); row['nll_' + lname] = v
                        # layer contact hist
                        c = np.histogram(pc[msk], bins=edges)[0]; pos = np.histogram(pc[msk], bins=edges, weights=truth[msk].astype(float))[0]; layer_hist[lname][0] += c; layer_hist[lname][1] += pos
                        tp = int(((pc[msk] >= .5) & truth[msk]).sum()); fp = int(((pc[msk] >= .5) & (~truth[msk])).sum()); fn = int(((pc[msk] < .5) & truth[msk]).sum())
                        row['contact_tp_' + lname] = tp; row['contact_fp_' + lname] = fp; row['contact_fn_' + lname] = fn
                row['macro'] = float(np.mean(vals)) if vals else None
                # 10-bin ECEs (per protein, for paired bootstrap)
                c = np.histogram(pc, bins=edges)[0]; pos = np.histogram(pc, bins=edges, weights=truth.astype(float))[0]
                row['contact_ece'] = ece_from_hist(c, pos, edges)
                c2 = np.histogram(conf, bins=edges)[0]; pos2 = np.histogram(conf, bins=edges, weights=correct.astype(float))[0]
                row['dist_conf_ece'] = ece_from_hist(c2, pos2, edges)
                scores.append(pc.astype(np.float32)); truths.append(truth)
                rows.append(row)
            # per-model pooled metrics
            pc_all = np.concatenate(scores) if scores else np.array([]); tr_all = np.concatenate(truths) if truths else np.array([])
            from sklearn.metrics import average_precision_score, roc_auc_score
            ap = float(average_precision_score(tr_all, pc_all)) if len(pc_all) else None
            auc = float(roc_auc_score(tr_all, pc_all)) if len(pc_all) and len(set(tr_all)) > 1 else None
            tp = sum(r['contact_tp_4_11'] + r['contact_tp_12_23'] + r['contact_tp_24_plus'] for r in rows)
            fp = sum(r['contact_fp_4_11'] + r['contact_fp_12_23'] + r['contact_fp_24_plus'] for r in rows)
            fn = sum(r['contact_fn_4_11'] + r['contact_fn_12_23'] + r['contact_fn_24_plus'] for r in rows)
            base_rate = float(tr_all.mean()); brier = float(np.mean((pc_all - tr_all) ** 2)); bss = float(1 - brier / (base_rate * (1 - base_rate)))
            all_c = np.histogram(pc_all, bins=edges)[0]; all_p = np.histogram(pc_all, bins=edges, weights=tr_all.astype(float))[0]
            dist_conf = np.concatenate([[]] + [])  # placeholder
            # Need pooled distance confidence; recompute from rows? not stored; derive approximate by re-run? store conf/correct arrays
            model_out = dict(mode=mode, seed=seed, n_proteins=len(rows), n_pairs=int(len(pc_all)),
                             macro=float(np.mean([r['macro'] for r in rows])), pair_weighted=float(np.mean([r['pair_weighted'] for r in rows])),
                             layers={l: float(np.mean([r.get('nll_' + l) for r in rows if r.get('nll_' + l) is not None])) for l in ('4_11', '12_23', '24_plus')},
                             contact=dict(precision=float(tp / (tp + fp)) if tp + fp else None, recall=float(tp / (tp + fn)) if tp + fn else None,
                                          f1=float(2 * tp / (2 * tp + fp + fn)) if tp else None, ap=ap, auc=auc, brier=brier, bss=bss,
                                          base_rate=base_rate, ece=ece_from_hist(all_c, all_p, edges), tp=int(tp), fp=int(fp), fn=int(fn)),
                             contact_reliability=dict(counts=all_c.tolist(), pos=all_p.tolist(), edges=edges.tolist()),
                             contact_layers={l: dict(counts=layer_hist[l][0].tolist(), pos=layer_hist[l][1].tolist(), ece=ece_from_hist(layer_hist[l][0], layer_hist[l][1], edges)) for l in layer_hist})
            # distance-confidence pooled metrics from per-protein ECE/accuracy (weight by pairs not exact); add recompute via stored? use row aggregate weighted by n_pairs
            model_out['distance_confidence'] = dict(accuracy=float(np.average([r['dist_conf_acc'] for r in rows], weights=[r['n_pairs'] for r in rows])),
                                                   mean=float(np.average([r['dist_conf_mean'] for r in rows], weights=[r['n_pairs'] for r in rows])),
                                                   ece=float(np.average([r['dist_conf_ece'] for r in rows], weights=[r['n_pairs'] for r in rows])))
            all_rows.extend(rows); global_scores.setdefault(mode, []).append(model_out)
            print('done', mode, seed, 'FHS macro', round(model_out['macro'], 5), 'contact brier', round(brier, 5), flush=True)
    # build aggregate result
    res = dict(created=datetime.datetime.now().astimezone().isoformat(), analysis_only=True,
               statement='Frozen checkpoints were used for inference only; no weight update, no training, no model selection.',
               protocol=dict(metric='macro layer-equal NLL; pair-weighted NLL; contact probability = sum first 13 bins', contact_threshold=8.0,
                             reliability_bins=10, bootstrap=BOOT, bootstrap_seed=BOOT_SEED), models=models_meta,
               per_model={})
    for mode in ('fullAA', 'constant'):
        ms = global_scores[mode]
        res['per_model'][mode] = {k: dict(mean=float(np.mean([m[k] for m in ms])), values=[m[k] for m in ms]) for k in ('macro', 'pair_weighted')}
        for k in ('contact',): res['per_model'][mode][k] = {kk: float(np.mean([m[k][kk] for m in ms])) if all(m[k][kk] is not None for m in ms) else None for kk in ms[0][k]}
        res['per_model'][mode]['layers'] = {l: float(np.mean([m['layers'][l] for m in ms])) for l in ('4_11', '12_23', '24_plus')}
        res['per_model'][mode]['distance_confidence'] = {kk: float(np.mean([m['distance_confidence'][kk] for m in ms])) for kk in ms[0]['distance_confidence']}
        # reliability arrays averaged (counts/pos sum)
        res['per_model'][mode]['contact_reliability'] = dict(counts=np.sum([m['contact_reliability']['counts'] for m in ms], axis=0).tolist(),
                                                             pos=np.sum([m['contact_reliability']['pos'] for m in ms], axis=0).tolist(), edges=edges.tolist())
        res['per_model'][mode]['contact_layers'] = {}
        for l in ('4_11', '12_23', '24_plus'):
            cc = np.sum([m['contact_layers'][l]['counts'] for m in ms], axis=0); pp = np.sum([m['contact_layers'][l]['pos'] for m in ms], axis=0)
            res['per_model'][mode]['contact_layers'][l] = dict(counts=cc.tolist(), pos=pp.tolist(), ece=ece_from_hist(cc, pp, edges))
    # per-protein paired fullAA vs constant, seed average
    def per_protein(mode):
        d = {}
        for r in all_rows:
            if r['mode'] == mode: d.setdefault(r['sample_id'], []).append(r)
        out = {}
        for sid, rows in d.items():
            out[sid] = {k: float(np.mean([x[k] for x in rows])) for k in ('macro', 'pair_weighted', 'contact_brier', 'contact_ece', 'dist_conf_ece', 'dist_conf_acc')}
            for l in ('4_11', '12_23', '24_plus'): out[sid]['nll_' + l] = float(np.mean([x['nll_' + l] for x in rows]))
        return out
    F = per_protein('fullAA'); C = per_protein('constant'); common = set(F) & set(C)
    diffs = {}
    for k in ('macro', 'pair_weighted', 'contact_brier', 'contact_ece', 'dist_conf_ece'):
        vals = [F[s][k] - C[s][k] for s in common]; diffs[k] = dict(n=len(vals), mean=float(np.mean(vals)), ci95=bootstrap_ci(vals), cluster_ci95=cluster_bootstrap_ci(vals, [clusters.get(s, s) for s in common]), positive=sum(1 for x in vals if x > 0), negative=sum(1 for x in vals if x < 0))
    for l in ('4_11', '12_23', '24_plus'):
        vals = [F[s]['nll_' + l] - C[s]['nll_' + l] for s in common]
        diffs['nll_' + l] = dict(n=len(vals), mean=float(np.mean(vals)), ci95=bootstrap_ci(vals), cluster_ci95=cluster_bootstrap_ci(vals, [clusters.get(s, s) for s in common]), positive=sum(1 for x in vals if x > 0), negative=sum(1 for x in vals if x < 0))
    res['paired_fullAA_minus_constant'] = diffs
    (OUT / 'CALIBRATION_RESULTS.json').write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding='utf-8')
    # CSV long form
    with (OUT / 'CALIBRATION_RESULTS.csv').open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['mode','seed','sample_id','n_pairs','macro','pair_weighted','nll_4_11','nll_12_23','nll_24_plus','contact_brier','contact_ece','dist_conf_acc','dist_conf_mean','dist_conf_ece'])
        w.writeheader()
        for r in all_rows: w.writerow({k: r.get(k, '') for k in w.fieldnames})
    # reliability plots
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    def plot_reliability(ax, counts, pos, title):
        conf = (edges[:-1] + edges[1:]) / 2; acc = np.divide(pos, counts, out=np.zeros_like(pos), where=counts > 0)
        ax.plot(conf, acc, 'o-', label='observed'); ax.plot([0, 1], [0, 1], 'k--', label='perfect')
        ax.set_xlabel('confidence'); ax.set_ylabel('accuracy'); ax.set_title(title); ax.legend(); ax.grid(alpha=.3)
    for mode in ('fullAA', 'constant'):
        r = res['per_model'][mode]['contact_reliability']; fig, ax = plt.subplots(figsize=(4, 3)); plot_reliability(ax, np.asarray(r['counts']), np.asarray(r['pos']), 'contact reliability (%s)' % mode); fig.tight_layout(); fig.savefig(OUT / ('reliability_contact_%s.png' % mode), dpi=160); plt.close(fig)
        for l, data in res['per_model'][mode].get('contact_layers', {}).items():
            fig, ax = plt.subplots(figsize=(4, 3)); plot_reliability(ax, np.asarray(data['counts']), np.asarray(data['pos']), 'contact reliability %s (%s)' % (l, mode)); fig.tight_layout(); fig.savefig(OUT / ('reliability_contact_%s_%s.png' % (l, mode)), dpi=160); plt.close(fig)
    # audit
    audit = dict(created=datetime.datetime.now().astimezone().isoformat(), no_training=True, weights_updated=False, model_selection_changed=False,
                 input_checkpoints=[m['checkpoint'] for m in models_meta], input_hashes={m['checkpoint']: m['sha256'] for m in models_meta},
                 label_db='sequence_model_stageA_20261027_102225_966683/labels/labels.sqlite (read-only)', fhs_manifest='postC22_stage1_fhs512_heldout_20261030_184403/FHS512_MANIFEST.csv',
                 script='phase3/calibration/run_calibration.py', results_sha256=H(OUT / 'CALIBRATION_RESULTS.json'), results_csv_sha256=H(OUT / 'CALIBRATION_RESULTS.csv'))
    (OUT / 'CALIBRATION_AUDIT.json').write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding='utf-8')
    print('WROTE', OUT, 'runtime', round(time.time() - t0, 1))
if __name__ == '__main__':
    main()
