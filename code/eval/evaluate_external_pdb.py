# One-time evaluation of frozen models on external_pdb_v1 (protocol frozen and hashed first).
import sys, json, csv, time
from pathlib import Path
import numpy as np
import torch
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); REV = ROOT / 'peerj_revision_20261030'
EXT = REV / 'phase2' / 'external_pdb'; RUNS = REV / 'phase2' / 'runs_data'
sys.path.insert(0, str(REV / 'phase2' / 'train'))
from train import FlexModel, eval_model, format_metrics, BASE_THRESHOLDS
SEEDS = (20261023, 20261024, 20261025); BOOT = 10000; BOOT_SEED = 20261030
def boot_ci(vals):
    v = np.asarray(sorted(vals), float); n = len(v); rng = np.random.default_rng(BOOT_SEED); idx = rng.integers(0, n, size=(BOOT, n)); m = v[idx].mean(1)
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]
def layer_stats(rows, layer):
    out = {}
    for r in rows:
        lp = r['layers'].get(layer, {})
        if lp.get('count'): out.setdefault(r['sample_id'], []).append(lp['nll'])
    return {k: float(np.mean(v)) for k, v in out.items()}
def main():
    z = np.load(EXT / 'external_pdb_coords.npz', allow_pickle=True)
    ids = list(z['sample_ids']); seqs = list(z['sequences']); lengths = list(z['lengths'])
    records = [dict(sample_id=s, amino_acid_sequence=q, sequence_length=int(L), chain_boundaries=[[0, int(L)]], split='external_pdb') for s, q, L in zip(ids, seqs, lengths)]
    labels = {}
    for s, L in zip(ids, lengths):
        coords = np.asarray(z[s + '__coords'], dtype=np.float64); mask = np.asarray(z[s + '__mask']).astype(bool)
        assert coords.shape[0] == L and mask.shape[0] == L
        labels[s] = (coords, mask)
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    configs = [('pairtrack', 1024, 20), ('base', 1024, 20)]
    res = {'set': 'external_pdb_v1', 'protocol_sha256': (REV / 'logs/EXTERNAL_PDB_PROTOCOL_v1_sha256.txt').read_text().strip(),
           'device': str(device), 'n_proteins': len(ids), 'n_missing_mask': int(sum((~m).sum() for _, m in labels.values())), 'configs': {}}
    for variant, size, budget in configs:
        key = '%s_train%d_e%d' % (variant, size, budget); block = {'rows': {}, 'delta': {}, 'layer_delta': {}}
        for mode in ('fullAA', 'constant'):
            rows = []
            for seed in SEEDS:
                ck = RUNS / variant / ('train%d' % size) / ('seed%d_b%d_%s' % (seed, budget, mode)) / 'checkpoint.pt'
                obj = torch.load(ck, map_location='cpu', weights_only=True)
                kw = dict(vocab=21, pairtrack=(variant == 'pairtrack'), aux_contact=(variant == 'pairtrack'), bins=90, dropout=0.0, use_tokens=True, use_comp=False)
                m = FlexModel(**kw); m.load_state_dict(obj['model'], strict=True); m.to(device)
                rows.extend(eval_model(m, records, labels, BASE_THRESHOLDS, mode, device))
            block['rows'][mode] = rows
            block[mode] = format_metrics(rows)
        f = {r['sample_id']: r['macro_NLL'] for r in block['rows']['fullAA']}
        c = {r['sample_id']: r['macro_NLL'] for r in block['rows']['constant']}
        common = set(f) & set(c); d = {s: c[s] - f[s] for s in common}
        block['delta'] = dict(n=len(d), mean=float(np.mean(list(d.values()))), median=float(np.median(list(d.values()))),
                              positive=sum(1 for x in d.values() if x > 1e-9), negative=sum(1 for x in d.values() if x < -1e-9), ci95=boot_ci(list(d.values())))
        for layer in ('4_11', '12_23', '24_plus'):
            lf = layer_stats(block['rows']['fullAA'], layer); lc = layer_stats(block['rows']['constant'], layer); common_l = set(lf) & set(lc)
            if common_l:
                dl = {s: lc[s] - lf[s] for s in common_l}; block['layer_delta'][layer] = dict(n=len(dl), mean=float(np.mean(list(dl.values()))), ci95=boot_ci(list(dl.values())))
        res['configs'][key] = block
        print(key, 'fullAA', round(block['fullAA']['macro_NLL'], 5), 'constant', round(block['constant']['macro_NLL'], 5), 'delta', round(block['delta']['mean'], 5), block['delta']['ci95'], flush=True)
    (EXT / 'EXTERNAL_PDB_RESULTS.json').write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding='utf-8')
    lines = ['# External PDB (2025-2026, 30%/80% MMseqs2-disjoint) — one-time frozen evaluation', '']
    for k, b in res['configs'].items():
        d = b['delta']
        lines.append('- **%s**: fullAA %.5f, constant %.5f, Δ %+.5f CI [%+.5f,%+.5f] (+%d/-%d, n=%d)' % (k, b['fullAA']['macro_NLL'], b['constant']['macro_NLL'], d['mean'], d['ci95'][0], d['ci95'][1], d['positive'], d['negative'], d['n']))
        for l, x in b['layer_delta'].items(): lines.append('  - %s: Δ %+.5f [%+.5f,%+.5f]' % (l, x['mean'], x['ci95'][0], x['ci95'][1]))
    (EXT / 'EXTERNAL_PDB_RESULTS.md').write_text('\n'.join(lines), encoding='utf-8')
    print('\n'.join(lines))
if __name__ == '__main__':
    main()
