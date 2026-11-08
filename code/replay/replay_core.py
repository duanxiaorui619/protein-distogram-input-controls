"""Portable saved-result replay (only saved scalar tables; no model, no new science)."""
import csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np

N_BOOT, SEED = 10000, 20261107

def rows(p):
    with open(p, encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def effects(root):
    d = root / '04_data' / 'scalars'
    out = {}
    x = {}
    for r in rows(d / 'P2_PER_PROTEIN_AUDIT.csv'):
        if r['mode'] in ('constant', 'fullAA'):
            x.setdefault((r['sample_id'], r['seed']), {})[r['mode']] = float(r['macro_NLL'])
    prot = defaultdict(list)
    for (sid, seed), m in x.items():
        if 'constant' in m and 'fullAA' in m:
            prot[sid].append(m['constant'] - m['fullAA'])
    out['P1_FHS_fullAA_constant'] = {k: sum(v) / len(v) for k, v in prot.items() if len(v) == 3}
    p2 = {}
    for r in rows(d / 'S2_CORRECTED_PER_PROTEIN.csv'):
        if r['group'] == 'shuffle_all':
            sv = json.loads(r['seed_R_json']); p2[r['sample_id']] = sum(float(v) for v in sv.values()) / len(sv)
    out['P2_FHS_whole_shuffle'] = p2
    x3 = {}
    for r in rows(d / 'EXTERNAL_PDB_PER_SEED.csv'):
        if r['config'] == 'pairtrack_train1024_e20':
            x3.setdefault((r['sample_id'], r['seed_inferred_from_frozen_loop']), {})[r['mode']] = float(r['nll'])
    p3 = defaultdict(list)
    for (sid, seed), m in x3.items():
        if 'constant' in m and 'fullAA' in m:
            p3[sid].append(m['constant'] - m['fullAA'])
    out['P3_recentPDB300_fullAA_constant'] = {k: sum(v) / len(v) for k, v in p3.items() if len(v) == 3}
    return out

def bootstrap(values, clusters=None):
    if clusters is not None:
        members = defaultdict(list)
        for sid in sorted(values):
            members[clusters[sid]].append(sid)
        cl = sorted(members)
        ys, starts, counts = [], [], []
        for c in cl:
            ss = members[c]; ys.extend(values[s] for s in ss); starts.append(sum(counts)); counts.append(len(ss))
        ys = np.asarray(ys); rng = np.random.Generator(np.random.PCG64(SEED)); est = np.empty(N_BOOT)
        for r in range(N_BOOT):
            draw = rng.choice(len(cl), size=len(cl), replace=True)
            tot = 0.0; cnt = 0
            for k in draw:
                s = starts[k]; n = counts[k]; tot += float(ys[s:s+n].sum()); cnt += n
            est[r] = tot / cnt
        return est
    ys = np.asarray([values[s] for s in sorted(values)]); rng = np.random.Generator(np.random.PCG64(SEED))
    est = np.empty(N_BOOT)
    for r in range(N_BOOT):
        est[r] = float(ys[rng.choice(len(ys), size=len(ys), replace=True)].sum()) / len(ys)
    return est
