"""Single-chain adapter around the study's model, loss and monitoring functions."""
import os
os.environ['CUBLAS_WORKSPACE_CONFIG'] = ':4096:8'
import csv, math, random, sys
from pathlib import Path
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F

if not __debug__:
    raise RuntimeError("Enable assertions to run the study checks.")
torch.use_deterministic_algorithms(True)
torch.set_num_threads(2)
ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
AA = 'ARNDCQEGHILKMFPSTWYV'
BASE_THRESHOLDS = tuple([2+.5*i for i in range(37)]+list(range(21,41))+list(range(42,81,2))+list(range(84,129,4)))
kw = dict(vocab=21,pairtrack=True,aux_contact=True,bins=90,dropout=0.,use_tokens=True,use_comp=False)
optim = dict(lr=.001,weight_decay=.0001,betas=(.9,.999),eps=1e-8)

def rows(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def sequence_batch(rows):
    # Training accumulates gradients over four independent single-chain passes.
    row, = rows
    s = row['amino_acid_sequence']
    n = len(s)
    assert n == row['sequence_length'] and row['chain_boundaries'] == [[0,n]]
    return dict(tokens=torch.tensor([[AA.index(letter)+1 for letter in s]],dtype=torch.long),
                sequence_lengths=torch.tensor([n]),chain_boundaries=torch.tensor([[0,0,n]]),
                attention_mask=torch.ones((1,n),dtype=torch.bool))

def dataset():
    coords = np.load(DATA/'ca.npy',allow_pickle=False)
    labels, groups = {}, {name:[] for name in ['train','dev','FHS','Holdout']}
    for row in rows(DATA/'chains.csv'):
        pos,n,key,split = int(row['offset']),int(row['length']),row['sample_id'],row['split']
        xyz = coords[pos:pos+n]
        mask = np.isfinite(xyz).all(axis=1)
        assert mask.sum() == int(row['resolved']) and key not in labels
        labels[key] = xyz,mask
        groups[split].append(dict(sample_id=key,amino_acid_sequence=row['sequence'],
                                  sequence_length=n,chain_boundaries=[[0,n]],split=split))
    assert [len(q) for q in groups.values()]==[1536,66,512,300]
    return groups,labels

def load_model(row,device):
    model = FlexModel(**kw) if row['model']=='pairtrack' else FlexModel()
    with np.load(ROOT/'weights'/row['file'],allow_pickle=False) as z:
        model.load_state_dict({key:torch.from_numpy(z[key]) for key in z.files},strict=True)
    return model.requires_grad_(False).eval().to(device)

def pure(r): return {k: r[k] for k in ('amino_acid_sequence', 'sequence_length', 'chain_boundaries')}

def sequence_masks_local(tokens, sequence_lengths, chain_boundaries, attention_mask, max_token=20):
    if tokens.dtype != torch.long or sequence_lengths.dtype != torch.long or chain_boundaries.dtype != torch.long or attention_mask.dtype != torch.bool: raise ValueError('DTYPE')
    b, n = tokens.shape
    valid = torch.arange(n, device=tokens.device)[None, :] < sequence_lengths[:, None]
    if not torch.equal(valid, attention_mask): raise ValueError('ATTENTION')
    if torch.any(tokens[~valid] != 0) or torch.any(tokens[valid] < 1) or torch.any(tokens[valid] > max_token): raise ValueError('ILLEGAL_TOKEN_PAD')
    starts = torch.zeros_like(tokens); chains = torch.full_like(tokens, -1)
    for k, length in enumerate(sequence_lengths.tolist()):
        end = 0
        for c, (aa, zz) in enumerate(chain_boundaries[chain_boundaries[:, 0] == k, 1:].tolist()):
            if aa != end or not aa < zz <= length: raise ValueError('CHAIN')
            starts[k, aa] = 1; chains[k, aa:zz] = c; end = zz
        if end != length: raise ValueError('CHAIN_END')
    sep = (torch.arange(n, device=tokens.device)[:, None] - torch.arange(n, device=tokens.device)[None, :]).abs()
    same = chains[:, :, None] == chains[:, None, :]; eligible = valid[:, :, None] & valid[:, None, :] & same & (sep[None] >= 4)
    return valid, starts, sep, same, eligible

class FlexModel(nn.Module):
    def __init__(self, vocab=21, d=64, n_layers=2, pairtrack=False, aux_contact=False, bins=90, dropout=0.0,
                 use_tokens=True, use_comp=False, pair_hidden=64):
        super().__init__()
        self.use_tokens = use_tokens; self.use_comp = use_comp; self.pairtrack = pairtrack; self.aux_contact = aux_contact
        self.bins = bins; self.d = d
        if use_tokens: self.tokens = nn.Embedding(vocab, d, padding_idx=0)
        if use_comp: self.comp = nn.Linear(20, d)
        self.chain_start = nn.Embedding(2, d)
        self.layers = nn.ModuleList([nn.TransformerEncoderLayer(d_model=d, nhead=4, dim_feedforward=128, dropout=dropout, activation='gelu', batch_first=True, norm_first=True) for _ in range(n_layers)])
        self.norm = nn.LayerNorm(d)
        p = torch.arange(256, dtype=torch.float32)[:, None]
        f = torch.exp(torch.arange(0, d, 2, dtype=torch.float32) * (-math.log(10000.) / d))
        pe = torch.zeros(256, d); pe[:, 0::2] = torch.sin(p * f); pe[:, 1::2] = torch.cos(p * f)
        self.register_buffer('position_encoding', pe, persistent=False)
        self.sep_embedding = nn.Embedding(33, 16)
        if pairtrack:
            self.relpos = nn.Embedding(33, 209)
            self.blocks = nn.ModuleList([nn.Sequential(nn.LayerNorm(209), nn.Linear(209, 128), nn.GELU(), nn.Dropout(dropout), nn.Linear(128, 209)) for _ in range(2)])
            self.head = nn.Linear(209, bins)
            if aux_contact: self.contact_head = nn.Linear(209, 1)
        else:
            layers = [nn.Linear(209, pair_hidden), nn.GELU()]
            if dropout > 0: layers.append(nn.Dropout(dropout))
            layers.append(nn.Linear(pair_hidden, bins)); self.pair_head = nn.Sequential(*layers)
    def forward(self, *, tokens, sequence_lengths, chain_boundaries, attention_mask):
        valid, starts, sep, same, eligible = sequence_masks_local(tokens, sequence_lengths, chain_boundaries, attention_mask, max_token=(21 if (self.use_tokens and self.tokens.num_embeddings == 22) else 20))
        b, n = tokens.shape
        if self.use_comp:
            oh = F.one_hot(tokens.clamp(min=1, max=20) - 1, num_classes=20).float() * valid[:, :, None]
            comp = oh.sum(1) / valid.sum(1, keepdim=True).clamp(min=1)
            emb = self.comp(comp)[:, None, :].expand(b, n, self.d)
        elif self.use_tokens:
            emb = self.tokens(tokens)
        else:
            emb = torch.zeros(b, n, self.d, dtype=torch.float32, device=tokens.device)
        x = (emb + self.chain_start(starts) + self.position_encoding[:n][None]) * valid[:, :, None]
        for layer in self.layers: x = layer(x, src_key_padding_mask=~valid)
        h = self.norm(x) * valid[:, :, None]
        out = []; contact = []
        for a in range(0, n, 32):
            z = min(a + 32, n); u = h[:, a:z, None, :]; v = h[:, None, :, :]
            feats = torch.cat([u + v, (u - v).abs(), u * v, self.sep_embedding(sep[a:z].clamp(max=32))[None].expand(b, -1, -1, -1), same[:, a:z, :, None].to(h.dtype)], dim=-1)
            if self.pairtrack:
                feats = feats + self.relpos(sep[a:z].clamp(max=32))[None].expand(b, -1, -1, -1)
                for blk in self.blocks: feats = feats + blk(feats)
                lg = self.head(feats)
                if self.aux_contact: contact.append(self.contact_head(feats)[..., 0])
            else:
                lg = self.pair_head(feats)
            out.append(lg)
        logits = torch.cat(out, dim=1); logits = (logits + logits.transpose(1, 2)) * .5
        logits = logits.masked_fill(~eligible[:, :, :, None], 0.)
        res = dict(logits=logits, eligible_pair_mask=eligible)
        if contact: res['contact_logits'] = torch.cat(contact, dim=1)
        return res

def to_batch(records, mode, device):
    b = sequence_batch([pure(r) for r in records])
    if mode == 'constant':
        b = dict(b); b['tokens'] = torch.where(b['attention_mask'], torch.ones_like(b['tokens']), torch.zeros_like(b['tokens']))
    elif mode == 'dedicated':
        b = dict(b); b['tokens'] = torch.where(b['attention_mask'], torch.full_like(b['tokens'], 21), torch.zeros_like(b['tokens']))
    for k, v in list(b.items()): b[k] = v.to(device) if torch.is_tensor(v) else v
    return b

def masked_dist_loss(logits, eligible, coords, mask, thresholds, aux_contact=None, aux_weight=0.1):
    n = logits.shape[1]
    safe = torch.where(mask[:, None], coords, torch.zeros_like(coords))
    d = torch.linalg.vector_norm(safe[:, None, :] - safe[None, :, :], dim=-1)
    thr = torch.tensor(thresholds, dtype=torch.float64, device=d.device)
    bins = torch.bucketize(d.to(torch.float64), thr, right=True)
    gap = torch.arange(n, device=logits.device)[None, :] - torch.arange(n, device=logits.device)[:, None]
    valid = eligible & mask[:, None] & mask[None, :] & (gap >= 4)
    layers = []
    for lo, hi in ((4, 11), (12, 23), (24, n)):
        m = valid & (gap >= lo) & (gap <= hi)
        if m.any(): layers.append(F.cross_entropy(logits[m].to(torch.float64), bins[m], reduction='mean'))
    loss = torch.stack(layers).mean()
    if aux_contact is not None:
        truth = (d < 8).float()[valid]
        cl = aux_contact[valid].float()
        loss = loss + aux_weight * F.binary_cross_entropy_with_logits(cl, truth)
    return loss

def eval_model(model, records, labels, thresholds, mode, device):
    model.eval(); rows = []
    with torch.no_grad():
        for r in records:
            b = to_batch([r], mode, device); o = model(**b)
            logits = o['logits'][0].detach().cpu().numpy(); elig = o['eligible_pair_mask'][0].detach().cpu().numpy()
            y, m = labels[r['sample_id']]; n = r['sequence_length']
            coords = torch.from_numpy(y); mask = torch.from_numpy(m); safe = torch.where(mask[:, None], coords, torch.zeros_like(coords))
            d = torch.linalg.vector_norm(safe[:, None, :] - safe[None, :, :], dim=-1).numpy()
            ii, jj = np.triu_indices(n, k=4); valid = elig[ii, jj] & m[ii] & m[jj]; gap = jj - ii
            z = logits[ii, jj, :][valid]; dd = d[ii, jj][valid]; gg = gap[valid]
            q = z - z.max(1, keepdims=True); logp = q - np.log(np.exp(q).sum(1, keepdims=True))
            tgt = np.searchsorted(thresholds, dd, side='right'); ce = -logp[np.arange(len(q)), tgt]
            lay = {}; layer_vals = []
            for name, lo, hi in (('4_11', 4, 11), ('12_23', 12, 23), ('24_plus', 24, 10 ** 9)):
                msk = (gg >= lo) & (gg <= hi)
                if msk.any():
                    v = float(ce[msk].mean()); lay[name] = dict(count=int(msk.sum()), nll=v); layer_vals.append(v)
                else: lay[name] = dict(count=0)
            pc = np.exp(logp)[:, :13].sum(1); truth = dd < 8
            tp = int(((pc >= .5) & truth).sum()); fp = int(((pc >= .5) & ~truth).sum()); fn = int(((pc < .5) & truth).sum())
            lay['overall'] = dict(count=int(valid.sum()), nll=float(ce.mean()), tp=tp, fp=fp, fn=fn,
                                  brier=float(((pc - truth) ** 2).mean()))
            rows.append(dict(sample_id=r['sample_id'], split=r.get('split', ''), macro_NLL=float(np.mean(layer_vals)), layers=lay))
    model.train()
    return rows

def format_metrics(rows):
    def m(key): return float(np.mean([r[key] for r in rows])) if rows else None
    def lm(layer, key): return float(np.mean([r['layers'][layer][key] for r in rows if r['layers'].get(layer, {}).get('count')])) if any(r['layers'].get(layer, {}).get('count') for r in rows) else None
    tp = sum(r['layers']['overall']['tp'] for r in rows); fp = sum(r['layers']['overall']['fp'] for r in rows); fn = sum(r['layers']['overall']['fn'] for r in rows)
    return dict(macro_NLL=m('macro_NLL'), layers={l: lm(l, 'nll') for l in ('4_11', '12_23', '24_plus')},
                contact=dict(tp=tp, fp=fp, fn=fn, precision=tp / (tp + fp) if tp + fp else 0., recall=tp / (tp + fn) if tp + fn else 0.))
