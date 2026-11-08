# S1 corrected calibration and aggregation from six frozen checkpoints (no training).
import sys, os, json, csv, hashlib, datetime, time
from pathlib import Path
import numpy as np
import torch
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); OUT = Path(r'D:\protein_recovery_work\q6_evidence_repair_20261102\run_20261102_095740')
P2 = ROOT / 'peerj_revision_20261030' / 'phase2'; P3 = ROOT / 'peerj_revision_20261101' / 'phase3'
S1 = ROOT / 'postC22_stage1_fhs512_heldout_20261030_184403'
sys.path.insert(0, str(P2 / 'train'))
from train import FlexModel, load_registry, load_labels, to_batch, BASE_THRESHOLDS
SEEDS = (20261023, 20261024, 20261025); EDGES = np.linspace(0.0, 1.0, 11)
def H(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for c in iter(lambda: f.read(1048576), b''): h.update(c)
    return h.hexdigest()
def load(p): return json.loads(Path(p).read_text(encoding='utf-8'))
def ece_from_stats(counts, sum_pred, sum_truth):
    counts = np.asarray(counts, float); sum_pred = np.asarray(sum_pred, float); sum_truth = np.asarray(sum_truth, float)
    total = counts.sum()
    if total <= 0: return None
    out = 0.0; valid = []
    for i in range(len(counts)):
        if counts[i] > 0:
            mean_pred = sum_pred[i] / counts[i]; observed = sum_truth[i] / counts[i]
            out += counts[i] / total * abs(observed - mean_pred); valid.append(i)
        else:
            valid.append(None)
    return float(out), valid
def auc_ap(scores, truth):
    scores = np.asarray(scores, np.float64); truth = np.asarray(truth, bool); n = len(scores)
    if n == 0 or truth.sum() == 0 or truth.sum() == n: return None, None
    order = np.argsort(-scores, kind='mergesort'); y = truth[order]
    tp = np.cumsum(y); fp = np.cumsum(~y); prec = tp / np.maximum(tp + fp, 1); rec = tp / truth.sum()
    ap = float(np.sum(np.diff(np.concatenate([[0.], rec])) * prec))
    # AUC via rank-sum
    ranks = np.empty(n, float); order2 = np.argsort(scores, kind='mergesort'); ranks[order2] = np.arange(1, n + 1)
    auc = float((ranks[truth].sum() - truth.sum() * (truth.sum() + 1) / 2) / (truth.sum() * (~truth).sum()))
    return auc, ap
def add_bin(counts, sum_pred, sum_truth, values, truths):
    idx = np.clip(np.digitize(values, EDGES[1:-1], right=False), 0, 9)
    np.add.at(counts, idx, 1.0); np.add.at(sum_pred, idx, values.astype(float)); np.add.at(sum_truth, idx, truths.astype(float))
def empty_bins(): return np.zeros(10), np.zeros(10), np.zeros(10)
def main():
    fhs_ids = [r['sample_id'] for r in csv.DictReader(open(S1 / 'FHS512_MANIFEST.csv', encoding='utf-8'))]
    reg = {r['sample_id']: r for r in load_registry(fhs_ids)}; labels = load_labels(fhs_ids)
    records = [dict(reg[s], split='fhs', sample_id=s) for s in fhs_ids]
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    checkpoint_pre = {}; checkpoint_post = {}
    # storage
    protein_rows = []; bin_stats = {}; summaries = {}
    old_nll_checks = {}
    t0 = time.time(); forward_calls = 0
    for mode in ('fullAA', 'constant'):
        for seed in SEEDS:
            ck = P2 / 'runs_data' / 'pairtrack' / 'train1024' / ('seed%d_b20_%s' % (seed, mode)) / 'checkpoint.pt'
            assert ck.exists(), ck
            checkpoint_pre[str(ck)] = H(ck)
            obj = torch.load(ck, map_location='cpu', weights_only=True)
            model = FlexModel(vocab=21, pairtrack=True, aux_contact=True, bins=90, dropout=0.0, use_tokens=True, use_comp=False)
            model.load_state_dict(obj['model'], strict=True); model.to(device); model.eval()
            score_all = []; truth_all = []
            for r in records:
                with torch.no_grad():
                    o = model(**to_batch([r], mode, device)); forward_calls += 1
                lg = o['logits'][0].detach().float().cpu().numpy(); elig = o['eligible_pair_mask'][0].detach().cpu().numpy()
                coords_np, mask = labels[r['sample_id']]; n = r['sequence_length']
                coords = torch.from_numpy(coords_np); mk = torch.from_numpy(mask); safe = torch.where(mk[:, None], coords, torch.zeros_like(coords))
                dist = torch.linalg.vector_norm(safe[:, None, :] - safe[None, :, :], dim=-1).numpy()
                ii, jj = np.triu_indices(n, k=4); valid = elig[ii, jj] & mask[ii] & mask[jj]; gap = jj[ii] if False else jj - ii
                z = lg[ii, jj, :][valid].astype(np.float64); dd = dist[ii, jj][valid]; gg = gap[valid]
                q = z - z.max(1, keepdims=True); p = np.exp(q - np.log(np.exp(q).sum(1, keepdims=True)))
                tgt = np.searchsorted(BASE_THRESHOLDS, dd, side='right'); ce = -np.log(np.clip(p[np.arange(len(p)), tgt], 1e-30, 1.0))
                pc = p[:, :13].sum(1); truth = dd < 8.0; conf = p.max(1); correct = (p.argmax(1) == tgt)
                score_all.append(pc.astype(np.float32)); truth_all.append(truth)
                # per-protein summary + per-layer bins
                row = dict(mode=mode, seed=seed, sample_id=r['sample_id'], n_pairs=int(len(pc)))
                for layer_name, lo, hi in (('overall', 0, 10 ** 9), ('4_11', 4, 11), ('12_23', 12, 23), ('24_plus', 24, 10 ** 9)):
                    msk = np.ones(len(pc), bool) if layer_name == 'overall' else ((gg >= lo) & (gg <= hi))
                    if not msk.any(): continue
                    ce_m = ce[msk]; pc_m = pc[msk]; tr_m = truth[msk]; conf_m = conf[msk]; cor_m = correct[msk]
                    row[layer_name] = dict(n=int(msk.sum()), ce_sum=float(ce_m.sum()), brier_sum=float(((pc_m - tr_m) ** 2).sum()),
                                           tp=int(((pc_m >= .5) & tr_m).sum()), fp=int(((pc_m >= .5) & (~tr_m)).sum()), fn=int(((pc_m < .5) & tr_m).sum()),
                                           nll=float(ce_m.mean()))
                    c, sp, st = empty_bins(); add_bin(c, sp, st, pc_m, tr_m)
                    bin_stats['%s|%d|%s|%s|contact' % (mode, seed, r['sample_id'], layer_name)] = dict(counts=c.tolist(), sum_pred=sp.tolist(), sum_truth=st.tolist())
                    c, sp, sc = empty_bins(); idx = np.clip(np.digitize(conf_m, EDGES[1:-1], right=False), 0, 9)
                    np.add.at(c, idx, 1.0); np.add.at(sp, idx, conf_m.astype(float)); np.add.at(sc, idx, cor_m.astype(float))
                    bin_stats['%s|%d|%s|%s|distconf' % (mode, seed, r['sample_id'], layer_name)] = dict(counts=c.tolist(), sum_pred=sp.tolist(), sum_correct=sc.tolist())
                protein_rows.append(row)
            # model/seed summary
            sc = np.concatenate(score_all); tr = np.concatenate(truth_all)
            auc, ap = auc_ap(sc, tr)
            # protein macro pair nll and layer-equal from rows
            pair_means = [np.sum([row[l]['ce_sum'] for row in protein_rows if row['mode'] == mode and row['seed'] == seed and l in row]) /
                          np.sum([row[l]['n'] for row in protein_rows if row['mode'] == mode and row['seed'] == seed and l in row]) for l in ('overall',)]
            summaries['%s|%d' % (mode, seed)] = dict(mode=mode, seed=seed, n_proteins=len(records), forward_calls=len(records),
                pooled_pair_weighted_nll=float(pair_means[0]) if pair_means else None, contact_auc=auc, contact_ap=ap,
                contact_brier=float(np.mean((sc - tr) ** 2)), contact_base_rate=float(tr.mean()))
            checkpoint_post[str(ck)] = H(ck)
            print('done', mode, seed, 'fwd', forward_calls, 'sec', round(time.time() - t0, 1), flush=True)
    # aggregate by model/seed: bins, ECE, NLL definitions
    metrics = {}
    for mode in ('fullAA', 'constant'):
        metrics[mode] = {}
        for seed in SEEDS:
            srows = [r for r in protein_rows if r['mode'] == mode and r['seed'] == seed]
            # layer-equal per protein
            prot_layer = {}
            for r in srows:
                vals = [r[l]['nll'] for l in ('4_11', '12_23', '24_plus') if l in r]
                prot_layer[r['sample_id']] = float(np.mean(vals)) if vals else float(r['overall']['nll'])
            # pair macro per protein
            pair_macro = {r['sample_id']: float(r['overall']['nll']) for r in srows}
            metrics[mode][seed] = dict(
                protein_layer_equal_nll=float(np.mean(list(prot_layer.values()))),
                protein_macro_pair_nll=float(np.mean(list(pair_macro.values()))),
                pooled_pair_weighted_nll=float(sum(r['overall']['ce_sum'] for r in srows) / sum(r['overall']['n'] for r in srows)),
                n_proteins=len(srows), n_pairs=int(sum(r['overall']['n'] for r in srows)),
                layer_nll={l: float(np.sum([r[l]['ce_sum'] for r in srows if l in r]) / np.sum([r[l]['n'] for r in srows if l in r])) for l in ('4_11', '12_23', '24_plus')})
            # ECEs from aggregated bins for overall and layers
            for layer_name in ('overall', '4_11', '12_23', '24_plus'):
                for kind in ('contact', 'distconf'):
                    cs = [bin_stats[k] for k in bin_stats if k.startswith('%s|%d|' % (mode, seed)) and k.endswith('|%s|%s' % (layer_name, kind))]
                    if not cs: continue
                    counts = np.sum([x['counts'] for x in cs], axis=0); sp = np.sum([x['sum_pred'] for x in cs], axis=0)
                    st = np.sum([x.get('sum_truth', x.get('sum_correct')) for x in cs], axis=0)
                    e = ece_from_stats(counts, sp, st)
                    metrics[mode][seed]['%s_%s' % (kind, layer_name)] = dict(ece=(e[0] if e else None), counts=counts.tolist(), sum_pred=sp.tolist(), sum_truth=st.tolist(), valid_bins=(e[1] if e else None))
            # contact metrics from aggregated TP/FP/FN overall
            tp = sum(r['overall']['tp'] for r in srows); fp = sum(r['overall']['fp'] for r in srows); fn = sum(r['overall']['fn'] for r in srows)
            metrics[mode][seed]['contact'] = dict(precision=float(tp / (tp + fp)) if tp + fp else None, recall=float(tp / (tp + fn)) if tp + fn else None,
                                                   f1=float(2 * tp / (2 * tp + fp + fn)) if tp else None, tp=int(tp), fp=int(fp), fn=int(fn),
                                                   brier=float(sum(r['overall']['brier_sum'] for r in srows) / sum(r['overall']['n'] for r in srows)))
    # model means across seeds
    model_summary = {}
    for mode in ('fullAA', 'constant'):
        ms = metrics[mode]
        model_summary[mode] = {k: float(np.mean([ms[s][k] for s in SEEDS])) for k in ('protein_layer_equal_nll', 'protein_macro_pair_nll', 'pooled_pair_weighted_nll')}
        tp = sum(ms[s]['contact']['tp'] for s in SEEDS); fp = sum(ms[s]['contact']['fp'] for s in SEEDS); fn = sum(ms[s]['contact']['fn'] for s in SEEDS)
        model_summary[mode]['contact'] = dict(tp=int(tp), fp=int(fp), fn=int(fn),
            precision=float(tp / (tp + fp)) if tp + fp else None, recall=float(tp / (tp + fn)) if tp + fn else None,
            f1=float(2 * tp / (2 * tp + fp + fn)) if tp else None,
            brier=float(np.mean([ms[s]['contact']['brier'] for s in SEEDS])))
        for kind in ('contact', 'distconf'):
            for layer in ('overall', '4_11', '12_23', '24_plus'):
                vals = [ms[s].get('%s_%s' % (kind, layer), {}).get('ece') for s in SEEDS]
                model_summary[mode]['%s_%s_ece' % (kind, layer)] = float(np.mean([v for v in vals if v is not None])) if any(v is not None for v in vals) else None
    # old NLL reproduction check
    old = {}
    for mode in ('fullAA', 'constant'):
        for seed in SEEDS:
            p = P2 / 'runs_data' / 'pairtrack' / 'train1024' / ('seed%d_b20_%s' % (seed, mode)) / 'eval_fhs.json'
            if p.exists():
                d = load(p); om = float(np.mean([r['macro_NLL'] for r in d['per_protein'] if r['split'] == 'fhs']))
                nm = metrics[mode][seed]['protein_layer_equal_nll']
                old['%s|%d' % (mode, seed)] = dict(old=om, corrected=nm, abs_diff=abs(om - nm))
    max_old = max(x['abs_diff'] for x in old.values())
    # pooled direct check
    direct = {}
    for mode in ('fullAA', 'constant'):
        for seed in SEEDS:
            srows = [r for r in protein_rows if r['mode'] == mode and r['seed'] == seed]
            direct['%s|%d' % (mode, seed)] = dict(pooled=float(sum(r['overall']['ce_sum'] for r in srows) / sum(r['overall']['n'] for r in srows)),
                                                  from_summary=metrics[mode][seed]['pooled_pair_weighted_nll'])
    # validation: perfect binary ECE
    c = np.array([100.]); sp = np.array([1.0]); st = np.array([1.0]); perfect = ece_from_stats(c, sp, st)[0]
    empty = ece_from_stats(np.array([0., 10.]), np.array([0., 9.]), np.array([0., 8.]))[0]
    validation = dict(perfect_binary_ece=perfect, empty_bin_ece=empty,
                      pooled_direct_equals_summary=all(abs(v['pooled'] - v['from_summary']) < 1e-12 for v in direct.values()),
                      old_nll_max_abs_diff=max_old, old_nll_details=old,
                      n_forward_calls=forward_calls, gpu_hours=(time.time() - t0) / 3600.0,
                      checkpoint_pre_post_equal=checkpoint_pre == checkpoint_post,
                      checkpoint_hashes=dict(pre=checkpoint_pre, post=checkpoint_post),
                      device=str(device), torch=torch.__version__)
    result = dict(created=datetime.datetime.now().astimezone().isoformat(), analysis_only=True, training_updates=0,
                  source='six frozen pairtrack_train1024_e20 checkpoints; FHS-512; no external labels',
                  definitions=dict(contact='distogram probability sum over bins 0..12; truth d<8 (d=8 assigned by historical searchsorted-right evaluation and noted)',
                                   ece='10 equal-width bins; mean_pred=sum_pred/count; observed=sum_truth/count; empty bins null; ECE=sum(count/total*abs(obs-mean_pred))',
                                   protein_layer_equal='mean CE within layer, mean over layers, mean over proteins',
                                   protein_macro_pair='mean CE over valid pairs within protein, mean over proteins',
                                   pooled_pair_weighted='sum CE / sum pairs per seed, mean over seeds'),
                  per_seed=metrics, model_summary=model_summary, validation=validation)
    (OUT / 'CALIBRATION_CORRECTED.json').write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
    # CSV per protein/layer
    fields = ['mode','seed','sample_id','n_pairs','layer','n','ce_sum','brier_sum','tp','fp','fn','nll']
    with (OUT / 'CALIBRATION_CORRECTED.csv').open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
        for r in protein_rows:
            for layer in ('overall', '4_11', '12_23', '24_plus'):
                if layer in r:
                    x = r[layer]; row = dict(mode=r['mode'], seed=r['seed'], sample_id=r['sample_id'], n_pairs=r['n_pairs'], layer=layer, n=x['n'], ce_sum=x['ce_sum'], brier_sum=x['brier_sum'], tp=x['tp'], fp=x['fp'], fn=x['fn'], nll=x['nll']); w.writerow(row)
    # bin stats compact JSON
    (OUT / 'CALIBRATION_BIN_STATS.json').write_text(json.dumps(bin_stats, ensure_ascii=False, indent=2), encoding='utf-8')
    (OUT / 'MINIMAL_VALIDATION.json').write_text(json.dumps(validation, ensure_ascii=False, indent=2), encoding='utf-8')
    # report
    lines = ['# S1 metric repair report', '', '**Analysis-only from frozen checkpoints; no optimizer, no backward, no weight update; training updates = 0.**', '',
             '## Corrected definitions and values', '- protein_layer_equal_nll: %.6f (fullAA), %.6f (constant)' % (model_summary['fullAA']['protein_layer_equal_nll'], model_summary['constant']['protein_layer_equal_nll']),
             '- protein_macro_pair_nll: %.6f (fullAA), %.6f (constant)' % (model_summary['fullAA']['protein_macro_pair_nll'], model_summary['constant']['protein_macro_pair_nll']),
             '- pooled_pair_weighted_nll: %.6f (fullAA), %.6f (constant)' % (model_summary['fullAA']['pooled_pair_weighted_nll'], model_summary['constant']['pooled_pair_weighted_nll']),
             '- contact precision / recall / F1 / Brier (fullAA): %.4f / %.4f / %.4f / %.5f' % (model_summary['fullAA']['contact']['precision'], model_summary['fullAA']['contact']['recall'], model_summary['fullAA']['contact']['f1'], model_summary['fullAA']['contact']['brier']),
             '- contact precision / recall / F1 / Brier (constant): %.4f / %.4f / %.4f / %.5f' % (model_summary['constant']['contact']['precision'], model_summary['constant']['contact']['recall'], model_summary['constant']['contact']['f1'], model_summary['constant']['contact']['brier']),
             '- corrected contact ECE (overall): %s (fullAA), %s (constant)' % (model_summary['fullAA'].get('contact_overall_ece'), model_summary['constant'].get('contact_overall_ece')),
             '- corrected distance-confidence ECE (overall): %s (fullAA), %s (constant)' % (model_summary['fullAA'].get('distconf_overall_ece'), model_summary['constant'].get('distconf_overall_ece')), '',
             '## Minimal validation', '- perfect binary ECE (100 samples, all p=0.01, one positive): %s' % perfect,
             '- empty-bin handling ECE: %s (empty bins are not plotted/used as observations)' % empty,
             '- pooled NLL equals sum(CE)/sum(pairs): %s' % validation['pooled_direct_equals_summary'],
             '- old FHS layer-equal NLL max absolute difference: %.3g (tolerance 1e-5)' % max_old,
             '- checkpoint hashes unchanged: %s' % validation['checkpoint_pre_post_equal'],
             '- forward calls: %d; GPU hours: %.3f' % (forward_calls, validation['gpu_hours']), '',
             '## Withdrawn values', '- Old contact/distance ECE values (bin-midpoint and per-protein weighted distance-confidence) are withdrawn. Old pair-weighted label (mean of per-protein pair NLL) is renamed protein_macro_pair_nll; pooled pair-weighted is reported separately.', '',
             '## Remaining caveat', '- The corrected ECE does not change the main NLL/contact conclusion by construction; it changes calibration numbers and must replace old values in the manuscript.']
    (OUT / 'METRIC_REPAIR_REPORT.md').write_text('\n'.join(lines), encoding='utf-8')
    print('WROTE S1', forward_calls, 'forwards', round(validation['gpu_hours'], 2), 'GPU h', 'max old diff', max_old)
if __name__ == '__main__':
    main()
