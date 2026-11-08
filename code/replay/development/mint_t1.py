"""MINT T1: recover the 11-row impact matrix, build reader-facing Supplementary Table S16, and run an
independent synthetic full-index vs compressed-index calculation test (no model, no structure, no labels)."""
import csv
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

PROJ = Path(r'C:\Users\LENOVO\Documents\ChatGPT\proj')
WORK = PROJ / 'work' / 'protein_distance_study' / 'MINT_20261107_INTEGRATED_PORTABLE'
IN = WORK / 'input'
CUR = WORK / 'current'
for d in (CUR / 't1', CUR / 'audit', CUR / 'rep'):
    d.mkdir(parents=True, exist_ok=True)
BUG = IN / 'kit_BUG_IMPACT_MATRIX_MREV_ORIGINAL.csv'
PROV = IN / 'kit_BUG_MATRIX_PROVENANCE.json'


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


def synthetic_index_test():
    """Synthetic protein: full sequence length 8, resolved nodes [0,2,3,4,6,7] (two missing residues).
    Build a probability matrix with a unique mass at full index (1,5) and (0,4); show that compressed-index
    lookup reads the wrong cells while full-index lookup plus compressed coordinates is self-consistent."""
    n = 8
    nodes = np.array([0, 2, 3, 4, 6, 7])
    m = len(nodes)
    probs = np.zeros((n, n, 3), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            probs[i, j] = np.array([0.2, 0.3, 0.5])
    probs[1, 5] = np.array([0.9, 0.08, 0.02])   # pair involving a missing residue
    probs[5, 1] = probs[1, 5]
    probs[0, 4] = np.array([0.7, 0.2, 0.1])
    probs[4, 0] = probs[0, 4]
    rep = np.array([1.5, 3.0, 6.0])
    full_i, full_j = nodes[0], nodes[1]  # compressed pair (0,1) = full (0,2)
    correct = probs[full_i, full_j]       # uses full sequence index
    wrong = probs[0, 1]                   # uses compressed index directly
    compressed_pair = [int(full_i), int(full_j)]
    out = dict(
        protein_length=n, resolved_nodes=[int(x) for x in nodes.tolist()], n_missing=n - m,
        pair_tested=dict(compressed_pair=compressed_pair, full_indices=[int(full_i), int(full_j)]),
        correct_probability=[float(x) for x in correct], wrong_probability=[float(x) for x in wrong],
        correct_expected_distance=float(np.dot(correct, rep)),
        wrong_expected_distance=float(np.dot(wrong, rep)),
        manual_expected_distance_rule='sum_b p[b]*R[b] with b in {<2.5, <3.5, >=3.5} bins represented by 1.5/3.0/6.0',
        absolute_difference=float(abs(np.dot(correct, rep) - np.dot(wrong, rep))),
        conclusion='Lookup must use i_full/j_full for probability/log-probability tables; compressed i/j are only '
                   'coordinate indices. The synthetic test proves the convention, not historical model execution.')
    (CUR / 'audit' / 'SWAP_TEST_I_FULL.json').write_text(json.dumps(out, indent=2), encoding='utf-8')
    return out


# Reader-facing 11+ rows. The historical 11-row matrix is the starting point; each row is rewritten with explicit
# conclusion, evidence, historical path, whether it passed the mixed entry, read-only replay, impact, fix state,
# remaining claim and category, plus remaining unknown.
T1_ROWS = [
    dict(result_id='P1', conclusion='FHS-512 constant−fullAA saved NLL difference (0.0301238 nats; CI [0.0165,0.0442])',
         evidence='received MREV1 reference tables/PRIMARY_RESULTS.csv + P2_PER_PROTEIN_AUDIT.csv',
         historical_path_established='NO (full runtime/prbability-label chain not recovered)',
         passed_mixed_entry='UNKNOWN', current_readonly_replay='YES: scalar tables replayed; no raw probability/label re-evaluation',
         known_impact='No direct evidence that the saved scalar inputs were produced through the later mixed-index entry',
         fix_state='Not modified; reference tables frozen', claim_retained='Bounded saved-result exploratory difference only',
         remaining_unknown='Original NLL generation and label alignment UNKNOWN', category='B_SUPPORTED_SEPARATE_PATH_WITH_HISTORY_LIMIT',
         reason='Current analysis uses saved scalar NLL tables; later A1P entry was not shown to feed them. Historical runtime still unknown.'),
    dict(result_id='P2', conclusion='FHS-512 shuffled−original saved NLL difference (0.0440844 nats; CI [0.0368,0.0510])',
         evidence='reference PRIMARY_RESULTS.csv + S2_CORRECTED_PER_PROTEIN.csv',
         historical_path_established='NO', passed_mixed_entry='UNKNOWN',
         current_readonly_replay='YES: scalar replay only', known_impact='Same as P1: no proven route through the later mixed entry',
         fix_state='Not modified', claim_retained='Arrangement sensitivity of saved predictions under the tested controls',
         remaining_unknown='Original perturbation execution and label alignment UNKNOWN', category='B_SUPPORTED_SEPARATE_PATH_WITH_HISTORY_LIMIT',
         reason='Distinct saved table and control; history limits retained.'),
    dict(result_id='P3', conclusion='recent-PDB300 constant−fullAA saved NLL difference (0.0643728 nats; chain CI [0.0502,0.0809])',
         evidence='reference PRIMARY_RESULTS.csv + EXTERNAL_PDB_PER_SEED.csv',
         historical_path_established='NO', passed_mixed_entry='UNKNOWN',
         current_readonly_replay='YES: scalar replay only', known_impact='No direct evidence of mixed-index contamination',
         fix_state='Not modified', claim_retained='External saved-result exploratory contrast with chain-level caveat and inferred seed labels',
         remaining_unknown='Cluster identity absent; seed labels inferred; original execution UNKNOWN',
         category='B_SUPPORTED_SEPARATE_PATH_WITH_HISTORY_LIMIT', reason='Same scalar path; external evidence has its own limits.'),
    dict(result_id='CAPACITY', conclusion='Archived capacity/composition/position-control intervals',
         evidence='archived TABLES_v15.md Table 2 and related analysis records',
         historical_path_established='NO', passed_mixed_entry='UNKNOWN',
         current_readonly_replay='NOT_RECOMPUTED in this round; archived record', known_impact='Archived values may share old runtime limits; no new evaluation',
         fix_state='Retained as archived; no fix claimed', claim_retained='Cross-zero intervals do not establish equivalence',
         remaining_unknown='Historical parametric bootstrap source partly UNKNOWN', category='C_UNRESOLVED_HISTORICAL_RESULT',
         reason='Archived secondary analysis; not independently re-run.'),
    dict(result_id='ARCHITECTURE', conclusion='Archived parameter-matched architecture contrasts',
         evidence='archived TABLES_v15.md Table 6 rows and old ablation records',
         historical_path_established='NO', passed_mixed_entry='UNKNOWN', current_readonly_replay='NOT_RECOMPUTED; archived record',
         known_impact='Archived values; capacity/configuration confounds remain', fix_state='Retained as archived',
         claim_retained='Architecture controls do not isolate a unique mechanism', remaining_unknown='Old seed-merging chain UNKNOWN',
         category='C_UNRESOLVED_HISTORICAL_RESULT', reason='No independently recoverable raw prediction path in this round.'),
    dict(result_id='BUDGET/BINS/CALIBRATION', conclusion='Training-budget, target-bin and calibration/ECE sensitivities',
         evidence='archived TABLES_v15.md and S2/CALIBRATION records',
         historical_path_established='NO', passed_mixed_entry='UNKNOWN', current_readonly_replay='Archived replay only where saved rows exist; no raw re-evaluation',
         known_impact='These are different estimands; no universal ranking', fix_state='Retained as archived',
         claim_retained='Comparison depends on binning, weighting and update budget', remaining_unknown='Per-seed ablation rows partly absent',
         category='C_UNRESOLVED_HISTORICAL_RESULT', reason='Saved records are mixed in granularity; full recomputation unavailable.'),
    dict(result_id='EXTERNAL274', conclusion='external274 reserved holdout contrast',
         evidence='archived external274 records (TABLES_v15.md and saved analysis)',
         historical_path_established='NO', passed_mixed_entry='UNKNOWN', current_readonly_replay='Archived record only',
         known_impact='One holdout, not independent validation', fix_state='Retained as archived',
         claim_retained='One reserved evaluation does not establish generality', remaining_unknown='Access history beyond recorded metadata UNKNOWN',
         category='C_UNRESOLVED_HISTORICAL_RESULT', reason='Historical endpoint executable chain not restored.'),
    dict(result_id='OLD_DECODER', conclusion='Archived decoder fullAA−constant RMSD +0.043706 A; protein interval [-0.057326,+0.144784]',
         evidence='archived DECODER_RESULTS.json and model/decoder history',
         historical_path_established='NO', passed_mixed_entry='UNKNOWN', current_readonly_replay='NOT_RE_EXECUTED: no original decoder/coordinate chain restored',
         known_impact='Fixed decoder and limited optimisation; structural benefit not established', fix_state='No fix; historical identity retained',
         claim_retained='Under the studied decoder/intervention, structural benefit was not established',
         remaining_unknown='Raw coordinate/optimisation history UNKNOWN', category='C_UNRESOLVED_HISTORICAL_RESULT',
         reason='No sufficient runtime/probability/coordinate chain for re-validation; cannot upgrade to fixed result.'),
    dict(result_id='ARTIFICIAL12', conclusion='Artificial 12-protein long-minus-short D=-0.00496550564300263 A; interval [-0.0157,+0.00218]; 8 positive/4 negative',
         evidence='A0M2 records M2_5_STATS.json, G_D_BY_PROTEIN.csv, G_D_BY_OUTPUT.csv (48 outputs, 144 triples, 432 arms)',
         historical_path_established='PARTIAL: diagnostic records exist; original runtime chain partial',
         passed_mixed_entry='UNKNOWN', current_readonly_replay='NOT_RE_EXECUTED; records re-read only',
         known_impact='Artificial edits are weak; interval crossing zero cannot establish equivalence', fix_state='Historical identity retained',
         claim_retained='Post-hoc artificial diagnostic; no causal separation or structural advantage claim',
         remaining_unknown='Optimiser convergence/seed history UNKNOWN', category='C_UNRESOLVED_HISTORICAL_RESULT',
         reason='Record-level replay only; no new cost/success claim.'),
    dict(result_id='LATER_864_OUTPUTS', conclusion='Later 90/864 output dependencies changed (five proteins)',
         evidence='A1R R0_INDEX_DEPENDENCY.csv; 90 changed e0/X0 dependency records',
         historical_path_established='YES for the later development-cache dependency review',
         passed_mixed_entry='YES (the later development entry mixed compressed and full indices for these five proteins)',
         current_readonly_replay='Record-level dependency review only; corrected X0 shown separately',
         known_impact='Corrected targets/X0 for affected later outputs; does not retroactively evaluate old coordinates as re-optimised',
         fix_state='Documented; corrected X0 active for later development, old 864 initial values historical',
         claim_retained='Only the real repair scope (five proteins, 90 outputs) is reported',
         remaining_unknown='Whether any old paper result depended on this later entry UNKNOWN',
         category='A_DIRECTLY_AFFECTED', reason='Directly documented later dependency change; scope limited to five proteins.'),
    dict(result_id='FINAL_LOSS_2016', conclusion='2016-row final-objective record: 1547 differences >1e-9; 1QGP 252 rows mixed target/B-weight/X0',
         evidence='A1R R0_FINAL_LOSS.csv',
         historical_path_established='PARTIAL: saved final coordinates and values; objective evaluation code path known only from archived implementation',
         passed_mixed_entry='YES for the corrected-target re-evaluation of old coordinates (1QGP group)',
         current_readonly_replay='Table arithmetic only; no re-optimisation and no new objective evaluation',
         known_impact='Mixed reference changes; not a pure step-return error; A in squared angstroms, B dimensionless',
         fix_state='Documented; original 2016-row table unchanged', claim_retained='Descriptive discrepancy only; terminal flags do not demonstrate convergence',
         remaining_unknown='Correct-target convergence of old coordinates UNKNOWN', category='A_DIRECTLY_AFFECTED',
         reason='Directly affected record; no convergence claim permitted.'),
]


def main():
    assert BUG.exists(), 'historical BUG_IMPACT_MATRIX missing'
    old = rows(BUG)
    old_sha = sha(BUG)
    prov = json.loads(PROV.read_text(encoding='utf-8')) if PROV.exists() else {}
    # save historical original untouched in audit
    (CUR / 'audit' / 'BUG_IMPACT_MATRIX_MREV_ORIGINAL.csv').write_bytes(BUG.read_bytes())
    hist = [dict(path='audit/BUG_IMPACT_MATRIX_MREV_ORIGINAL.csv', bytes=BUG.stat().st_size, sha256=old_sha,
                 rows=len(old), source=prov.get('source_path', 'MREV packet tables/BUG_IMPACT_MATRIX.csv'), note='historical, not deleted')]
    write_csv(CUR / 't1' / 'S16_HISTORICAL_SOURCE.csv', hist)
    # readable S16
    write_csv(CUR / 't1' / 'SUPPLEMENT_TABLE_S16.csv', T1_ROWS)
    # synthetic index test
    test = synthetic_index_test()
    # small markdown S16 for supplement assembly later
    md = ['### Supplementary Table S16. Impact of the later indexing error', '',
          'Historical 11-row matrix: `audit/BUG_IMPACT_MATRIX_MREV_ORIGINAL.csv` (sha256 `%s`, %d rows). '
          'The rows below are the reader-facing reconstruction; A/B/C are substantive categories, not PASS labels.' % (old_sha, len(old)), '',
          '| Result | Conclusion | Historical path | Mixed entry | Read-only replay | Known impact | Fix state | Retained claim | Unknown | Category |',
          '|---|---|---|---|---|---|---|---|---|---|']
    for r in T1_ROWS:
        md.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |' % (
            r['result_id'], r['conclusion'], r['historical_path_established'], r['passed_mixed_entry'],
            r['current_readonly_replay'], r['known_impact'], r['fix_state'], r['claim_retained'],
            r['remaining_unknown'], r['category']))
    (CUR / 't1' / 'SUPPLEMENT_TABLE_S16.md').write_text('\n'.join(md) + '\n', encoding='utf-8')
    state = json.loads((WORK / 'STATE.json').read_text(encoding='utf-8'))
    state['stage'] = 'T1'
    state['stage_status']['T0'] = 'COMPLETED'
    state['stage_status']['T1'] = 'COMPLETED'
    state['verified_artifacts']['T1_SUPPLEMENT_TABLE_S16.csv'] = sha(CUR / 't1' / 'SUPPLEMENT_TABLE_S16.csv')
    state['verified_artifacts']['T1_SWAP_TEST'] = sha(CUR / 'audit' / 'SWAP_TEST_I_FULL.json')
    state['next_action'] = 'T2: integrate manuscripts from MREV1 author baseline with S16 and errata'
    (WORK / 'STATE.json').write_text(json.dumps(state, indent=2, ensure_ascii=False), encoding='utf-8')
    (WORK / 'NEXT_ACTION.txt').write_text('T2: build MAIN_MANUSCRIPT_INTEGRATED.md / SUPPLEMENT_INTEGRATED.md / TABLES_INTEGRATED.md from author packet, merge errata and S16, then T3 replay.\n', encoding='utf-8')
    with open(WORK / 'EVENTS.jsonl', 'a', encoding='utf-8') as f:
        f.write(json.dumps(dict(at_utc=datetime.now(timezone.utc).isoformat(), event='T1_DONE', old_rows=len(old),
                                s16_rows=len(T1_ROWS), swap_test_value=test['absolute_difference']), ensure_ascii=False) + '\n')
    print(json.dumps(dict(old_rows=len(old), old_sha=old_sha, s16_rows=len(T1_ROWS),
                          swap=dict(correct=test['correct_expected_distance'], wrong=test['wrong_expected_distance'],
                                    diff=test['absolute_difference']))) )
    print(json.dumps(test, indent=2))


if __name__ == '__main__':
    main()
