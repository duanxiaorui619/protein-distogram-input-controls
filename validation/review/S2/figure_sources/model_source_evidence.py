"""Standalone model definitions for the selected pair-track and capacity-control checkpoints.

Copied from the actual training implementations (train.py / train_capacity.py), with no
filesystem or old-project imports. State-dict keys are preserved.
"""
import math
import torch
from torch import nn
import torch.nn.functional as F

ALPHABET = 'ARNDCQEGHILKMFPSTWYV'
VOCAB = {aa: i + 1 for i, aa in enumerate(ALPHABET)}
# 89 distance thresholds used by all 90-bin models in this project.
THRESHOLDS = tuple([2 + 0.5 * i for i in range(37)] + list(range(21, 41)) + list(range(42, 81, 2)) + list(range(84, 129, 4)))
assert len(THRESHOLDS) == 89


def sequence_masks_local(tokens, sequence_lengths, chain_boundaries, attention_mask, max_token=20):
    if tokens.dtype != torch.long or sequence_lengths.dtype != torch.long or chain_boundaries.dtype != torch.long or attention_mask.dtype != torch.bool:
        raise ValueError('DTYPE')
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
    same = chains[:, :, None] == chains[:, None, :]
    eligible = valid[:, :, None] & valid[:, None, :] & same & (sep[None] >= 4)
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


class CapModel(nn.Module):
    """P2 capacity-matched composition/position model (203,597 parameters)."""
    def __init__(self, vocab=21, d=64, n_layers=2, bins=90, dropout=0.0, input_mode='comp'):
        super().__init__(); self.input_mode = input_mode; self.vocab = vocab; self.d = d; self.bins = bins
        self.tokens = nn.Embedding(vocab, d, padding_idx=0)
        self.chain_start = nn.Embedding(2, d)
        self.layers = nn.ModuleList([nn.TransformerEncoderLayer(d_model=d, nhead=4, dim_feedforward=128, dropout=dropout, activation='gelu', batch_first=True, norm_first=True) for _ in range(n_layers)])
        self.norm = nn.LayerNorm(d)
        p = torch.arange(256, dtype=torch.float32)[:, None]; f = torch.exp(torch.arange(0, d, 2, dtype=torch.float32) * (-math.log(10000.) / d))
        pe = torch.zeros(256, d); pe[:, 0::2] = torch.sin(p * f); pe[:, 1::2] = torch.cos(p * f)
        self.register_buffer('position_encoding', pe, persistent=False)
        self.sep_embedding = nn.Embedding(33, 16); self.relpos = nn.Embedding(33, 209)
        self.blocks = nn.ModuleList([nn.Sequential(nn.LayerNorm(209), nn.Linear(209, 128), nn.GELU(), nn.Dropout(dropout), nn.Linear(128, 209)) for _ in range(2)])
        self.head = nn.Linear(209, bins); self.contact_head = nn.Linear(209, 1)

    def forward(self, *, tokens, sequence_lengths, chain_boundaries, attention_mask):
        valid, starts, sep, same, eligible = sequence_masks_local(tokens, sequence_lengths, chain_boundaries, attention_mask, max_token=20)
        b, n = tokens.shape
        if self.input_mode == 'comp':
            oh = F.one_hot(tokens.clamp(min=1, max=20) - 1, num_classes=20).float() * valid[:, :, None]
            comp = oh.sum(1) / valid.sum(1, keepdim=True).clamp(min=1)
            emb = (comp @ self.tokens.weight[1:21])[:, None, :].expand(b, n, self.d)
        elif self.input_mode == 'pos':
            emb = torch.zeros(b, n, self.d, dtype=torch.float32, device=tokens.device)
        else:
            emb = self.tokens(tokens)
        x = (emb + self.chain_start(starts) + self.position_encoding[:n][None]) * valid[:, :, None]
        for layer in self.layers: x = layer(x, src_key_padding_mask=~valid)
        h = self.norm(x) * valid[:, :, None]
        out = []; contact = []
        for a in range(0, n, 32):
            z = min(a + 32, n); u = h[:, a:z, None, :]; v = h[:, None, :, :]
            feats = torch.cat([u + v, (u - v).abs(), u * v, self.sep_embedding(sep[a:z].clamp(max=32))[None].expand(b, -1, -1, -1), same[:, a:z, :, None].to(h.dtype)], dim=-1)
            feats = feats + self.relpos(sep[a:z].clamp(max=32))[None].expand(b, -1, -1, -1)
            for blk in self.blocks: feats = feats + blk(feats)
            out.append(self.head(feats)); contact.append(self.contact_head(feats)[..., 0])
        logits = torch.cat(out, dim=1); logits = (logits + logits.transpose(1, 2)) * .5; logits = logits.masked_fill(~eligible[:, :, :, None], 0.)
        return dict(logits=logits, eligible_pair_mask=eligible, contact_logits=torch.cat(contact, dim=1))
