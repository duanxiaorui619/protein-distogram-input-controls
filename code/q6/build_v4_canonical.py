# Build v4 canonical numbers from Q5 evidence + S1 corrections + S2 post-hoc results.
import sys, json, csv, datetime, hashlib
from pathlib import Path
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); OUT = Path(r'D:\protein_recovery_work\q6_evidence_repair_20261102\run_20261102_095740')
old = json.loads((ROOT / 'peerj_revision_20261101/phase3/CANONICAL_NUMBERS.json').read_text(encoding='utf-8'))
cal = json.loads((OUT / 'CALIBRATION_CORRECTED.json').read_text(encoding='utf-8')); ece = json.loads((OUT / 'S1_PAIRED_ECE_NLL.json').read_text(encoding='utf-8'))
s2 = json.loads((OUT / 'S2_RESULTS.json').read_text(encoding='utf-8')); p2 = json.loads((OUT / 'P2_CLUSTER_REANALYSIS.json').read_text(encoding='utf-8'))
split = json.loads((OUT / 'SPLIT_AUDIT.json').read_text(encoding='utf-8'))
entries = []
def add(key, value, unit, source, pointer, ci=None, n=None, status='active', note=''):
    entries.append(dict(key=key, value=value, unit=unit, ci_low=(ci[0] if ci else ''), ci_high=(ci[1] if ci else ''), n=(n if n is not None else ''),
                        source_file=source, source_pointer=pointer, status=status, note=note))
# retain non-P1 Q5 canonical entries
for e in old['entries']:
    if e['key'].startswith('P1/'): continue
    entries.append(dict(e, status='active', note=e.get('note', '') + ' (retained Q5 value)'))
# withdraw old P1/ECE values explicitly
for e in old['entries']:
    if e['key'].startswith('P1/'):
        entries.append(dict(e, key='WITHDRAWN/' + e['key'], status='withdrawn', note='withdrawn after Q5 review F02/F03: bin-midpoint ECE or mean-of-per-protein pair NLL; replaced by S1 corrected entries'))
# S1 corrected
ms = cal['model_summary']
for mode in ('fullAA','constant'):
    m = ms[mode]
    add('S1/%s/protein_layer_equal_nll' % mode, m['protein_layer_equal_nll'], 'NLL', 'CALIBRATION_CORRECTED.json', 'model_summary.%s.protein_layer_equal_nll' % mode)
    add('S1/%s/protein_macro_pair_nll' % mode, m['protein_macro_pair_nll'], 'NLL', 'CALIBRATION_CORRECTED.json', 'model_summary.%s.protein_macro_pair_nll' % mode)
    add('S1/%s/pooled_pair_weighted_nll' % mode, m['pooled_pair_weighted_nll'], 'NLL', 'CALIBRATION_CORRECTED.json', 'model_summary.%s.pooled_pair_weighted_nll' % mode)
    for k in ('precision','recall','f1','brier'):
        add('S1/%s/contact_%s' % (mode,k), m['contact'][k], 'metric', 'CALIBRATION_CORRECTED.json', 'model_summary.%s.contact.%s' % (mode,k))
    add('S1/%s/contact_ECE_pooled' % mode, m['contact_overall_ece'], 'ECE', 'CALIBRATION_CORRECTED.json', 'model_summary.%s.contact_overall_ece' % mode, note='corrected: actual mean predicted confidence, non-empty bins')
    add('S1/%s/distconf_ECE_pooled' % mode, m['distconf_overall_ece'], 'ECE', 'CALIBRATION_CORRECTED.json', 'model_summary.%s.distconf_overall_ece' % mode, note='corrected: actual mean predicted confidence, non-empty bins')
    for layer in ('4_11','12_23','24_plus'):
        vv = [cal['per_seed'][mode][str(s)]['layer_nll'][layer] for s in (20261023,20261024,20261025)]
        add('S1/%s/NLL_%s' % (mode,layer), float(sum(vv)/len(vv)), 'NLL', 'CALIBRATION_CORRECTED.json', 'per_seed.%s.*.layer_nll.%s (mean of 3 seeds)' % (mode,layer))
for metric,key in (('protein_layer_equal','S1/paired/protein_layer_equal_constant_minus_fullAA'),('protein_macro_pair','S1/paired/protein_macro_pair_constant_minus_fullAA')):
    x=ece['nll_aggregations'][metric + '_constant_minus_fullAA']; add(key, x['mean'], 'NLL', 'S1_PAIRED_ECE_NLL.json', 'nll_aggregations.'+metric+'_constant_minus_fullAA', ci=x['cluster_ci95'], n=512, note='positive = constant worse; cluster bootstrap')
add('S1/paired/pooled_pair_weighted_constant_minus_fullAA', ece['nll_aggregations']['pooled_pair_weighted_constant_minus_fullAA'], 'NLL', 'S1_PAIRED_ECE_NLL.json', 'nll_aggregations.pooled_pair_weighted_constant_minus_fullAA', note='pooled; no bootstrap')
for kind in ('contact','distconf'):
    add('S1/%s_ECE_protein_macro_fullAA' % kind, ece['ece']['fullAA|overall|%s' % kind], 'ECE', 'S1_PAIRED_ECE_NLL.json', 'ece.fullAA|overall|%s' % kind)
    add('S1/%s_ECE_protein_macro_constant' % kind, ece['ece']['constant|overall|%s' % kind], 'ECE', 'S1_PAIRED_ECE_NLL.json', 'ece.constant|overall|%s' % kind)
    x=ece['paired']['overall|%s' % kind]; add('S1/paired/%s_ECE_fullAA_minus_constant' % kind, x['mean'], 'ECE', 'S1_PAIRED_ECE_NLL.json', 'paired.overall|%s' % kind, ci=x['cluster_ci95'], n=512, note='per-protein-macro ECE difference; negative means fullAA lower')
# P2 cluster
for k,x in p2['effects'].items():
    add('S1/P2_cluster/%s' % k, x['mean'], 'NLL', 'P2_CLUSTER_REANALYSIS.json', 'effects.%s.mean' % k, ci=x['cluster_ci95'], n=512, note='cluster resampling; point estimate retained; crosses_zero=%s' % x['crosses_zero'])
# F01
for small,big in ((128,256),(128,512),(128,1024),(256,512),(256,1024),(512,1024)):
    x=split['train_containment']['%d_in_%d' % (small,big)]
    add('F01/train%d_subset_train%d' % (small,big), x['sample_contained'], 'bool', 'SPLIT_AUDIT.json', 'train_containment.%d_in_%d' % (small,big), note='actual manifest containment; only 128 subsets are true')
# S2
a=s2['aggregates']
for g in ('shuffle_all','block8','circular_shift'):
    add('S2/%s/mean_d' % g, a[g]['mean_d'], 'NLL', 'S2_RESULTS.json', 'aggregates.%s.mean_d' % g, ci=a[g]['cluster_ci95'], n=512, note='post-hoc; d=NLL_original - mean perturbed; negative=order destruction lowered NLL')
    add('S2/%s/mean_TV' % g, a[g]['mean_tv'], 'TV', 'S2_RESULTS.json', 'aggregates.%s.mean_tv' % g, n=512)
for mode in ('constant','comp','pos'):
    add('S2/negative_%s_pass' % mode, s2['negative_controls'][mode]['pass_'], 'bool', 'S2_RESULTS.json', 'negative_controls.%s.pass_' % mode)
add('S2/training_updates', 0, 'updates', 'S2_RESULTS.json', 'training_updates', note='no training')
add('S2/forward_calls', s2['forward_calls'], 'calls', 'S2_RESULTS.json', 'forward_calls', note='S2 total incl precheck')
add('PROJECT/forward_calls_total', 39952, 'calls', 'S2_AUDIT.json', 'forward_calls.total', note='S1 6144 incl failed retry + S2 33808')
add('PROJECT/training_updates', 0, 'updates', 'S2_AUDIT.json', 'training_updates', note='no new training')
# write
(OUT / 'CANONICAL_NUMBERS_v4.json').write_text(json.dumps(dict(created=datetime.datetime.now().astimezone().isoformat(), entries=entries), ensure_ascii=False, indent=2), encoding='utf-8')
fields=['key','value','unit','ci_low','ci_high','n','source_file','source_pointer','status','note']
with (OUT / 'CANONICAL_NUMBERS_v4.csv').open('w', encoding='utf-8', newline='') as f:
    w=csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(entries)
print('canonical v4 entries', len(entries), 'withdrawn', sum(1 for e in entries if e['status']=='withdrawn'))
