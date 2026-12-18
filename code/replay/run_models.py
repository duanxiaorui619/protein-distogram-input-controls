"""Strict CPU loading and comparison to the original 18 CPU forward hashes."""
import argparse, csv, hashlib, json, sys
from pathlib import Path
import numpy as np
import torch

ALPHABET = 'ARNDCQEGHILKMFPSTWYV'
ROLES = ('pairtrack_fullAA','pairtrack_constant','capacity_comp','capacity_pos','base_fullAA','base_constant')
INPUT_MODE = {'pairtrack_fullAA':'fullAA','pairtrack_constant':'constant','capacity_comp':'comp','capacity_pos':'pos','base_fullAA':'fullAA','base_constant':'constant'}
SEEDS = (20261023,20261024,20261025)

def sha(p):
    h = hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda: f.read(1<<20), b''): h.update(b)
    return h.hexdigest()

def rows(p):
    with open(p, encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--root', default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument('--out', default='')
    a=ap.parse_args(); root=Path(a.root).resolve(); out=Path(a.out) if a.out else root/'reproduction'/'output'/'models'
    out.mkdir(parents=True, exist_ok=True); torch.set_num_threads(1)
    import importlib.util
    spec=importlib.util.spec_from_file_location('arch', str(root/'models/source/model.py'))
    M=importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
    seq=''.join(l.strip() for l in (root/'models/examples/example.fa').read_text().splitlines() if not l.startswith('>'))
    known={}
    for r in rows(root/'results/model_checks/INFERENCE_LEDGER.csv'):
        if r['tag']=='initial':
            if hashlib.sha256(seq.encode()).hexdigest() != r['input_sha256']:
                raise ValueError("Example sequence differs from the historical input")
            path = root/'models/checkpoints'/("%s_seed%s.pt" % (r['role'],r['seed']))
            if sha(path) != r['checkpoint_sha256']:
                raise ValueError("Checkpoint digest differs: " + path.name)
            known[(r['role'], int(r['seed']))]=r['logits_sha256']
    if set(known) != {(role, seed) for role in ROLES for seed in SEEDS}:
        raise ValueError("Incomplete historical ledger")
    ledger=[]
    for role in ROLES:
        for seed in SEEDS:
            ck=torch.load(root/'models/checkpoints'/('%s_seed%d.pt'%(role,seed)), map_location='cpu', weights_only=True)
            sd=ck['model'] if isinstance(ck,dict) and 'model' in ck else ck
            net=M.CapModel(input_mode='comp' if role=='capacity_comp' else 'pos') if role.startswith('capacity') else (M.FlexModel(pairtrack=True, aux_contact=True) if role.startswith('pairtrack') else M.FlexModel(pairtrack=False))
            net.load_state_dict(sd, strict=True); net.eval()
            tok=np.array([ALPHABET.index(c)+1 for c in seq],dtype=np.int64)[None]
            if INPUT_MODE[role] in ('constant','pos'): tok[...]=1
            b=dict(tokens=torch.as_tensor(tok), sequence_lengths=torch.as_tensor([len(seq)]),
                   chain_boundaries=torch.as_tensor([[0,0,len(seq)]],dtype=torch.long),
                   attention_mask=torch.ones((1,len(seq)),dtype=torch.bool))
            with torch.no_grad(): o=net(**b)['logits'].detach().cpu().numpy().astype(np.float32)
            while o.ndim>3 and o.shape[0]==1: o=o[0]
            h=hashlib.sha256(np.ascontiguousarray(o).tobytes()).hexdigest()
            k=(role,seed); ledger.append(dict(role=role,seed=seed,logits_sha256=h,relocation_matches_initial=(h==known[k]),params=sum(p.numel() for p in net.parameters())))
    ok=all(r['relocation_matches_initial'] for r in ledger)
    (out/'MODEL_FORWARD_LEDGER.csv').write_text('')
    with open(out/'MODEL_FORWARD_LEDGER.csv','w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(ledger[0].keys())); w.writeheader(); w.writerows(ledger)
    (out/'MODEL_FORWARD_SUMMARY.json').write_text(json.dumps(dict(status='PASS' if ok else 'MISMATCH', forwards=len(ledger), relocation_identical=ok, note='Comparison to archived CPU hashes only. Backend differences can affect exact equality.'),indent=2),encoding='utf-8')
    print(json.dumps(dict(status='PASS' if ok else 'MISMATCH',forwards=len(ledger),relocation_identical=ok)))
    return 0 if ok else 3

if __name__=='__main__':
    sys.exit(main())
