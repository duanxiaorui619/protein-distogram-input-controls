"""Strict role-specific loader for the 18 frozen checkpoints (A1P).
Usage:
  python models/loader/load_model.py --role pairtrack_fullAA --seed 20261023 --fasta models/examples/example.fa
Model input: complete amino-acid sequence, chain boundaries, attention mask; labels/coordinates never enter.
"""
import argparse, json, math
from pathlib import Path
import numpy as np
import torch
import importlib.util

ROLES = ('pairtrack_fullAA','pairtrack_constant','capacity_comp','capacity_pos','base_fullAA','base_constant')
INPUT_MODE = {'pairtrack_fullAA':'fullAA','pairtrack_constant':'constant','capacity_comp':'comp',
              'capacity_pos':'pos','base_fullAA':'fullAA','base_constant':'constant'}
ALPHABET = 'ARNDCQEGHILKMFPSTWYV'

def load(role, seed, root):
    spec = importlib.util.spec_from_file_location('arch', str(Path(root)/'source'/'model.py'))
    M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
    ck = torch.load(Path(root)/'checkpoints'/('%s_seed%d.pt'%(role,seed)), map_location='cpu', weights_only=True)
    sd = ck['model'] if isinstance(ck, dict) and 'model' in ck else ck
    if role.startswith('capacity'):
        net = M.CapModel(input_mode='comp' if role=='capacity_comp' else 'pos')
    elif role.startswith('pairtrack'):
        net = M.FlexModel(pairtrack=True, aux_contact=True)
    else:
        net = M.FlexModel(pairtrack=False)
    net.load_state_dict(sd, strict=True); net.eval()
    return net, M

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--role', required=True, choices=ROLES)
    ap.add_argument('--seed', type=int, required=True); ap.add_argument('--fasta', required=True)
    ap.add_argument('--root', default=str(Path(__file__).resolve().parent.parent))
    a = ap.parse_args()
    seq = ''.join(l.strip() for l in Path(a.fasta).read_text().splitlines() if not l.startswith('>'))
    net, M = load(a.role, a.seed, a.root)
    tok = np.array([ALPHABET.index(c)+1 for c in seq], dtype=np.int64)[None]
    if INPUT_MODE[a.role] in ('constant','pos'):
        tok[...] = 1
    dev = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    net.to(dev)
    b = dict(tokens=torch.as_tensor(tok, device=dev), sequence_lengths=torch.as_tensor([len(seq)], device=dev),
             chain_boundaries=torch.as_tensor([[0,0,len(seq)]], dtype=torch.long, device=dev),
             attention_mask=torch.ones((1,len(seq)), dtype=torch.bool, device=dev))
    with torch.no_grad(): out = net(**b)
    print(json.dumps(dict(role=a.role, seed=a.seed, params=sum(p.numel() for p in net.parameters()),
                          logits_shape=list(out['logits'].shape), bins=90)))

if __name__ == '__main__':
    main()
