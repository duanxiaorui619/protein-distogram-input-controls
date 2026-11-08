"""MINT T4: checkpoint role map (12 core vs 18 instances), strict CPU loads and limited real forwards.
Two forwards per unique weight are run here; the third relocation forward is reserved for T6 cleanroom
under the shared 90-forward cap (3 x 18 = 54 planned)."""
import csv
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import torch

PROJ = Path(r'C:\Users\LENOVO\Documents\ChatGPT\proj')
WORK = PROJ / 'work' / 'protein_distance_study' / 'MINT_20261107_INTEGRATED_PORTABLE'
IN = WORK / 'input'
CUR = WORK / 'current'
OUT = Path(r'D:\\protein_recovery_work\\mint_t4_stage')
OUT.mkdir(parents=True, exist_ok=True)
A1P = IN / 'a1p_model_bundle'
Q15 = IN / 'q15_model_archive'
ROLES = ('pairtrack_fullAA', 'pairtrack_constant', 'capacity_comp', 'capacity_pos', 'base_fullAA', 'base_constant')
SEEDS = (20261023, 20261024, 20261025)
INPUT_MODE = {'pairtrack_fullAA': 'fullAA', 'pairtrack_constant': 'constant', 'capacity_comp': 'comp',
              'capacity_pos': 'pos', 'base_fullAA': 'fullAA', 'base_constant': 'constant'}
ALPHABET = 'ARNDCQEGHILKMFPSTWYV'


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def save_csv(p, data):
    if not data:
        Path(p).write_text('', encoding='utf-8'); return
    fields = []
    for r in data:
        for k in r:
            if k not in fields:
                fields.append(k)
    with open(p, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fields, restval='')
        w.writeheader(); w.writerows(data)


def main():
    t_start = time.time()
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    import importlib.util
    spec = importlib.util.spec_from_file_location('arch', str(A1P / 'source' / 'model.py'))
    M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
    # role map: A1P 18 vs q15 12 by weight hash
    q15_hash = {}
    for p in sorted((Q15 / 'checkpoints').glob('*.pt')):
        q15_hash[sha(p)] = p.name
    rows = []
    for role in ROLES:
        for seed in SEEDS:
            p = A1P / 'models' / 'checkpoints' / ('%s_seed%d.pt' % (role, seed))
            h = sha(p)
            q15_name = q15_hash.get(h, '')
            rows.append(dict(role=role, seed=seed, dataset_role=('CORE_12' if q15_name else 'FROZEN_18_EXTRA'),
                             checkpoint='models/checkpoints/' + p.name, bytes=p.stat().st_size, sha256=h,
                             matches_q15_core=q15_name or 'NO_MATCH_IN_Q15_12',
                             config='models/configs/%s_seed%d.json' % (role, seed),
                             input_mode=INPUT_MODE[role],
                             independent_model_claim='NO: role/alias of a shared frozen architecture; do not count as independent method'))
    save_csv(OUT / 'CHECKPOINT_ROLE_MAP.csv', rows)
    n_unique = len({r['sha256'] for r in rows})
    n_core = sum(1 for r in rows if r['dataset_role'] == 'CORE_12')
    # example input
    seq = ''.join(l.strip() for l in (A1P / 'examples' / 'example.fa').read_text().splitlines() if not l.startswith('>'))
    saved = np.load(A1P / 'examples' / 'example_output_pairtrack_fullAA_20261023.npz')
    saved_logits = saved['logits'].astype(np.float64)
    saved_probs = saved['probs'].astype(np.float64)
    saved_elig = saved['eligible'].astype(bool)
    ledger = []
    fwd = 0
    fidelity = {}


    def forward(role, seed, tag):
        nonlocal fwd
        ck = torch.load(A1P / 'models' / 'checkpoints' / ('%s_seed%d.pt' % (role, seed)), map_location='cpu',
                        weights_only=True)
        sd = ck['model'] if isinstance(ck, dict) and 'model' in ck else ck
        if role.startswith('capacity'):
            net = M.CapModel(input_mode='comp' if role == 'capacity_comp' else 'pos')
        elif role.startswith('pairtrack'):
            net = M.FlexModel(pairtrack=True, aux_contact=True)
        else:
            net = M.FlexModel(pairtrack=False)
        net.load_state_dict(sd, strict=True)
        net.eval()
        params = sum(p.numel() for p in net.parameters())
        tok = np.array([ALPHABET.index(c) + 1 for c in seq], dtype=np.int64)[None]
        if INPUT_MODE[role] in ('constant', 'pos'):
            tok[...] = 1
        b = dict(tokens=torch.as_tensor(tok), sequence_lengths=torch.as_tensor([len(seq)]),
                 chain_boundaries=torch.as_tensor([[0, 0, len(seq)]], dtype=torch.long),
                 attention_mask=torch.ones((1, len(seq)), dtype=torch.bool))
        t0 = time.time()
        with torch.no_grad():
            out = net(**b)
        logits = out['logits'].detach().cpu().numpy().astype(np.float32)
        while logits.ndim > 3 and logits.shape[0] == 1:
            logits = logits[0]
        dt = time.time() - t0
        fwd += 1
        h = hashlib.sha256(np.ascontiguousarray(logits).tobytes()).hexdigest()
        row = dict(tag=tag, role=role, seed=seed, input_mode=INPUT_MODE[role], params=params,
                   logits_shape='x'.join(map(str, logits.shape)), logits_sha256=h, elapsed_s=round(dt, 4),
                   input_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                   checkpoint_sha256=sha(A1P / 'models' / 'checkpoints' / ('%s_seed%d.pt' % (role, seed))))
        ledger.append(row)
        return logits, row

    # first and repeat forwards for all unique weights (18 x 2 = 36 forwards)
    first = {}
    for role in ROLES:
        for seed in SEEDS:
            l1, r1 = forward(role, seed, 'initial')
            l2, r2 = forward(role, seed, 'repeat')
            first[(role, seed)] = (l1, r1, r2)
            if not np.array_equal(l1, l2):
                r2['repeat_bitwise_equal'] = 'NO'
            else:
                r2['repeat_bitwise_equal'] = 'YES'
            if role == 'pairtrack_fullAA' and seed == 20261023:
                d = np.abs(l1.astype(np.float64) - saved_logits)
                fidelity = dict(role=role, seed=seed, saved_output='examples/example_output_pairtrack_fullAA_20261023.npz',
                                max_abs_logit_diff=float(d.max()), mean_abs_logit_diff=float(d.mean()),
                                atol=1e-5, rtol=1e-4,
                                logits_pass=bool(np.allclose(l1.astype(np.float64), saved_logits, atol=1e-5, rtol=1e-4)),
                                saved_logits_sha256=hashlib.sha256(np.ascontiguousarray(saved['logits']).tobytes()).hexdigest(),
                                generated_logits_sha256=r1['logits_sha256'])
                # probs from logits for saved check
                p = torch.softmax(torch.as_tensor(l1, dtype=torch.float64), dim=-1).numpy()
                dp = np.abs(p - saved_probs)
                lig = saved_elig
                fidelity.update(max_abs_prob_diff=float(dp[lig].max()), prob_pass=bool(np.allclose(p[lig], saved_probs[lig], atol=1e-6, rtol=1e-4)),
                                eligible_shape_equal=bool(p.shape == saved_probs.shape),
                                eligible_mass_note='eligible mask saved with example output; generated logits compared on full matrix')
    save_csv(OUT / 'INFERENCE_LEDGER.csv', ledger)
    lib = dict(created=datetime.now(timezone.utc).isoformat(), n_weights=len(rows), n_unique_weights=n_unique,
               n_core_12=n_core, n_extra_base_6=len(rows) - n_core,
               torch=torch.__version__, cpu_threads=torch.get_num_threads(),
               forwards_used_here=fwd, forwards_planned_cleanroom=18, forward_total_cap=90,
               strict_loads_ok=len(rows), fidelity_example=fidelity,
               note='Two forwards per unique weight here; the third relocation forward belongs to T6 cleanroom. '
                    'Other roles have no saved expected output and are functional checks only, not prediction reproductions.')
    (OUT / 'MODEL_CHECK_REPORT.json').write_text(json.dumps(lib, indent=2), encoding='utf-8')
    print(json.dumps(dict(role_rows=len(rows), n_unique=n_unique, n_core=n_core, forwards=fwd,
                          fidelity=fidelity, elapsed_s=round(time.time() - t_start, 2)), indent=2))


if __name__ == '__main__':
    main()
