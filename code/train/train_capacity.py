# P2 optional: capacity-matched composition-only / position-only controls with the SAME pair-track skeleton.
# Parameter count is identical (203,597): the token embedding table is kept but used as a composition
# dictionary (comp) or left unused (pos); all other modules/loss/optimiser/data/budget are unchanged.
import sys, os, json, csv, time, math, random, argparse, datetime, hashlib
from pathlib import Path
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work'); REV = ROOT / 'peerj_revision_20261030'; P2 = REV / 'phase2'
P3 = ROOT / 'peerj_revision_20261101' / 'phase3'; OUTROOT = P3 / 'capacity_controls'
sys.path.insert(0, str(P2 / 'train'))
from train import load_registry, load_labels, to_batch, eval_model, format_metrics, masked_dist_loss, sequence_masks_local, BASE_THRESHOLDS
S1 = ROOT / 'postC22_stage1_fhs512_heldout_20261030_184403'

class CapModel(nn.Module):
    def __init__(self, vocab=21, d=64, n_layers=2, bins=90, dropout=0.0, input_mode='comp'):
        super().__init__(); self.input_mode = input_mode; self.vocab = vocab; self.d = d; self.bins = bins
        self.tokens = nn.Embedding(vocab, d, padding_idx=0)
        self.chain_start = nn.Embedding(2, d)
        self.layers = nn.ModuleList([nn.TransformerEncoderLayer(d_model=d, nhead=4, dim_feedforward=128, dropout=dropout, activation='gelu', batch_first=True, norm_first=True) for _ in range(n_layers)])
        self.norm = nn.LayerNorm(d)
        p = torch.arange(256, dtype=torch.float32)[:, None]; f = torch.exp(torch.arange(0, d, 2, dtype=torch.float32) * (-math.log(10000.) / d))
        pe = torch.zeros(256, d); pe[:, 0::2] = torch.sin(p * f); pe[:, 1::2] = torch.cos(p * f)
        self.register_buffer('position_encoding', pe, persistent=False)
        self.sep_embedding = nn.Embedding(33, 16)
        self.relpos = nn.Embedding(33, 209)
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

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--input-mode', required=True, choices=['comp', 'pos']); ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--budget', type=int, default=20); ap.add_argument('--out', required=True); ap.add_argument('--device', default='cuda')
    a = ap.parse_args(); out = Path(a.out); assert not out.exists(); out.mkdir(parents=True)
    device = torch.device(a.device); torch.manual_seed(a.seed); random.seed(a.seed)
    try: torch.use_deterministic_algorithms(True)
    except Exception: pass
    train_ids = [x['sample_id'] for x in json.loads((P2 / 'data' / 'train1024_manifest.json').read_text(encoding='utf-8'))['samples']]
    dev_ids = [x['sample_id'] for x in json.loads((P2 / 'data' / 'dev66_manifest.json').read_text(encoding='utf-8'))['samples']]
    fhs_ids = [r['sample_id'] for r in csv.DictReader(open(S1 / 'FHS512_MANIFEST.csv', encoding='utf-8'))]
    reg = {r['sample_id']: r for r in load_registry(train_ids + dev_ids + fhs_ids)}
    tr = [dict(reg[s], split='train') for s in train_ids]; dv = [dict(reg[s], split='dev') for s in dev_ids]; fh = [dict(reg[s], split='fhs') for s in fhs_ids]
    labels = load_labels(train_ids + dev_ids + fhs_ids)
    model = CapModel(input_mode=a.input_mode).to(device); params = sum(p.numel() for p in model.parameters())
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4, betas=(.9, .999), eps=1e-8); curve = []
    for epoch in range(1, a.budget + 1):
        model.train(); idx = list(range(len(tr))); random.Random(a.seed + epoch).shuffle(idx); losses = []
        for begin in range(0, len(tr), 4):
            rr = [tr[i] for i in idx[begin:begin + 4]]; opt.zero_grad(set_to_none=True); ls = []
            for r in rr:
                b = to_batch([r], 'fullAA', device); o = model(**b)
                coords = torch.from_numpy(labels[r['sample_id']][0]).to(device); mask = torch.from_numpy(labels[r['sample_id']][1]).to(device)
                loss = masked_dist_loss(o['logits'][0], o['eligible_pair_mask'][0], coords, mask, BASE_THRESHOLDS, o['contact_logits'][0])
                (loss / 4).backward(); ls.append(float(loss.detach()))
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0); opt.step(); losses.append(float(np.mean(ls)))
        if epoch % 5 == 0 or epoch == a.budget:
            rows = eval_model(model, dv, labels, BASE_THRESHOLDS, 'fullAA', device); mm = format_metrics(rows)
            curve.append(dict(epoch=epoch, train_loss=float(np.mean(losses)), dev_macro_NLL=mm['macro_NLL'], dev_layers=mm['layers']))
            print('cap %s seed=%d epoch=%d/%d dev=%.6f' % (a.input_mode, a.seed, epoch, a.budget, mm['macro_NLL']), flush=True)
    dev_rows = eval_model(model, dv, labels, BASE_THRESHOLDS, 'fullAA', device); fhs_rows = eval_model(model, fh, labels, BASE_THRESHOLDS, 'fullAA', device)
    meta = dict(input_mode=a.input_mode, seed=a.seed, budget=a.budget, params=params, device=a.device, created=datetime.datetime.now().astimezone().isoformat(),
                architecture='same pair-track skeleton as pairtrack_train1024_e20; token embedding reused as composition dictionary (comp) or unused (pos)',
                protocol_sha256=hashlib.sha256((ROOT / 'PHASE2_NEXT_ROUTE_AI_EXECUTION_PLAN_20261101.md').read_bytes()).hexdigest(), torch=torch.__version__, cuda=torch.cuda.is_available())
    (out / 'run_meta.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
    (out / 'eval_dev.json').write_text(json.dumps(dict(per_protein=dev_rows, metrics=format_metrics(dev_rows)), ensure_ascii=False), encoding='utf-8')
    (out / 'eval_fhs.json').write_text(json.dumps(dict(per_protein=fhs_rows, metrics=format_metrics(fhs_rows)), ensure_ascii=False), encoding='utf-8')
    (out / 'train_curve.json').write_text(json.dumps(curve, indent=2), encoding='utf-8')
    torch.save(dict(model=model.state_dict(), input_mode=a.input_mode, seed=a.seed, budget=a.budget), out / 'checkpoint.pt')
    print('DONE cap', a.input_mode, a.seed, 'FHS', format_metrics(fhs_rows)['macro_NLL'], 'params', params, flush=True)
if __name__ == '__main__':
    main()
