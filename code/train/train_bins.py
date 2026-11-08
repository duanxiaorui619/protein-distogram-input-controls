# Phase B4 target-bin sensitivity runner (CPU or CUDA).
# Exact copy of phase2/train/train.py with the target binning parameterised:
# the architecture and training protocol are unchanged; only (i) the distance thresholds,
# (ii) the number of output bins, and (iii) the number of bins summed for the contact
# probability are scheme-dependent.
#
# Schemes (thresholds are right-closed upper edges; final bin is [last, inf)):
#   36 bins: thresholds 2,4,...,70 A (35 thresholds; bin 0 = (-inf,2], ..., bin 35 = (70,inf))
#            contact probability = bins with upper threshold <= 8 A -> 4 bins
#   18 bins: thresholds 4,8,...,68 A (17 thresholds; final bin [68,inf))
#            contact probability = bins with upper threshold <= 8 A -> 2 bins
#   90 bins: the original phase2/train/train.py scheme (89 thresholds, 13 contact bins);
#            included only for regression-testing the refactor against train.py.
import sys, os, io, json, csv, time, math, random, hashlib, sqlite3, argparse, datetime
os.environ.setdefault('CUBLAS_WORKSPACE_CONFIG', ':4096:8')
from pathlib import Path
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(r'D:\protein_recovery_work')
REV = ROOT / 'peerj_revision_20261030'
S2 = ROOT / 'postC22_stage2a_seeds2425_40ep_20261030_190604'
A = ROOT / 'sequence_model_stageA_20261027_102225_966683'
DB = A / 'labels' / 'labels.sqlite'
REL = S2 / 'release_seed2425'
sys.path.insert(0, str(REL / 'code'))
from batching import sequence_batch
from c15_model import THRESHOLDS as BASE_THRESHOLDS
BASE_THRESHOLDS = tuple(BASE_THRESHOLDS)
QQ = 'SELECT sequence_length,seqres_indices,author_residue_ids,residue_letters,label_mask,coordinates,coordinates_sha256,mapping_sha256 FROM coordinates WHERE sample_id=?'
AA = 'ARNDCQEGHILKMFPSTWYV'
TIE = 1e-9

# Scheme definitions. contact_bins is derived (bins whose right edge <= 8 A), never hardcoded in eval.
SCHEMES = {
    '90': tuple(BASE_THRESHOLDS),                              # original scheme, 89 thresholds / 90 bins
    '36': tuple(float(x) for x in range(2, 71, 2)),            # 2,4,...,70 -> 35 thresholds / 36 bins
    '18': tuple(float(x) for x in range(4, 69, 4)),            # 4,8,...,68 -> 17 thresholds / 18 bins
}
CONTACT_BINS_EXPECTED = {'90': 13, '36': 4, '18': 2}

def scheme_info(scheme):
    thresholds = SCHEMES[scheme]
    bins = len(thresholds) + 1
    contact_bins = int(sum(1 for t in thresholds if t <= 8.0))
    # ---- hard sanity gates (fail before any expensive work)
    assert thresholds and len(thresholds) == bins - 1, (scheme, len(thresholds), bins)
    assert all(float(thresholds[i]) < float(thresholds[i + 1]) for i in range(len(thresholds) - 1)), scheme
    assert all(math.isfinite(float(t)) for t in thresholds), scheme
    assert contact_bins == CONTACT_BINS_EXPECTED[scheme], (scheme, contact_bins, CONTACT_BINS_EXPECTED[scheme])
    assert 0 < contact_bins < bins, (scheme, contact_bins, bins)
    assert all(float(thresholds[i]) <= 8.0 for i in range(contact_bins)), scheme
    assert float(thresholds[contact_bins]) > 8.0, scheme
    return dict(thresholds=thresholds, bins=bins, contact_bins=contact_bins)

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

def load(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def H(b): return hashlib.sha256(b).hexdigest()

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

# ---------- data
_REG = None
def load_registry(ids):
    global _REG
    if _REG is None:
        _REG = {}
        with (A / 'SEQUENCE_REGISTRY.csv').open(encoding='utf-8-sig', newline='') as f:
            for row in csv.DictReader(f):
                if row['sample_id'] in ids:
                    _REG[row['sample_id']] = dict(sample_id=row['sample_id'], amino_acid_sequence=row['amino_acid_sequence'],
                                                  sequence_length=int(row['sequence_length']), chain_boundaries=json.loads(row['chain_boundaries']))
    return [_REG[s] for s in ids if s in _REG]

def load_labels(ids):
    labels = {}
    conn = sqlite3.connect(DB.as_uri() + '?mode=ro&immutable=1', uri=True)
    try:
        for sid in ids:
            row = conn.execute(QQ, (sid,)).fetchone(); assert row is not None, sid
            n, indices, authors, letters, mask, blob, coord_sha, mapping_sha = row
            indices = json.loads(indices); authors = json.loads(authors)
            assert len(blob) == 24 * len(indices) and hashlib.sha256(blob).hexdigest() == coord_sha
            canonical = json.dumps(dict(indices=indices, author_ids=authors, letters=letters), sort_keys=True, separators=(',', ':')).encode()
            assert hashlib.sha256(canonical).hexdigest() == mapping_sha and len(indices) >= 40
            obs = np.frombuffer(blob, dtype='<f8').reshape(-1, 3).astype(np.float64); assert np.isfinite(obs).all()
            tgt = np.full((n, 3), np.nan); tgt[indices] = obs
            labels[sid] = (tgt, np.array([x == '1' for x in mask], dtype=bool))
    finally: conn.close()
    return labels

def manifest_ids(path):
    m = load(path)['samples']; return [x['sample_id'] for x in m]

def transform(records, mode):
    if mode == 'constant':
        out = []
        for r in records:
            rr = dict(r); rr['_mode'] = 'constant'; out.append(rr)
        return out
    return records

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

# ---------- evaluation
def eval_model(model, records, labels, thresholds, contact_bins, mode, device):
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
            pc = np.exp(logp)[:, :contact_bins].sum(1); truth = dd < 8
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

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--variant', required=True, choices=['base', 'vocab22', 'comp', 'pos', 'pairtrack'])
    ap.add_argument('--mode', required=True, choices=['fullAA', 'constant', 'dedicated', 'comp', 'pos'])
    ap.add_argument('--train-manifest', required=True); ap.add_argument('--dev-manifest', required=True)
    ap.add_argument('--fhs-manifest', default=str(ROOT / 'postC22_stage1_fhs512_heldout_20261030_184403' / 'FHS512_MANIFEST.csv'))
    ap.add_argument('--seed', type=int, required=True); ap.add_argument('--budget', type=int, required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--device', default='cpu')
    ap.add_argument('--scheme', required=True, choices=sorted(SCHEMES.keys()), help='target binning scheme')
    ap.add_argument('--dropout', type=float, default=0.0)
    a = ap.parse_args()
    si = scheme_info(a.scheme); THRESHOLDS = si['thresholds']; BINS = si['bins']; CONTACT_BINS = si['contact_bins']
    out = Path(a.out); assert not out.exists(); out.mkdir(parents=True)
    t0 = time.time(); device = torch.device(a.device)
    torch.manual_seed(a.seed); random.seed(a.seed)
    try: torch.use_deterministic_algorithms(True)
    except Exception: pass
    train_ids = manifest_ids(a.train_manifest); dev_ids = manifest_ids(a.dev_manifest)
    fhs_ids = [r['sample_id'] for r in csv.DictReader(open(a.fhs_manifest, encoding='utf-8'))]
    train = load_registry(train_ids + dev_ids + fhs_ids)
    byid = {r['sample_id']: r for r in train}
    tr = [byid[s] for s in train_ids]; dv = [byid[s] for s in dev_ids]; fh = [byid[s] for s in fhs_ids]
    for r, sp in [(x, 'train') for x in tr] + [(x, 'dev') for x in dv] + [(x, 'fhs') for x in fh]: r['split'] = sp
    labels = load_labels(train_ids + dev_ids + fhs_ids)
    kw = dict(vocab=(22 if a.variant == 'vocab22' else 21), pairtrack=(a.variant == 'pairtrack'),
              aux_contact=(a.variant == 'pairtrack'), bins=BINS, dropout=a.dropout,
              use_tokens=(a.variant not in ('comp', 'pos')), use_comp=(a.variant == 'comp'))
    model = FlexModel(**kw).to(device)
    params = sum(p.numel() for p in model.parameters())
    base_params = sum(p.numel() for p in FlexModel().parameters())
    print('scheme=%s bins=%d thresholds=%d contact_bins=%d first=%s last=%s params=%d' % (
        a.scheme, BINS, len(THRESHOLDS), CONTACT_BINS, THRESHOLDS[:3], THRESHOLDS[-1:], params), flush=True)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4, betas=(.9, .999), eps=1e-8)
    curve = []
    for epoch in range(1, a.budget + 1):
        model.train(); idx = list(range(len(tr))); random.Random(a.seed + epoch).shuffle(idx); losses = []
        for begin in range(0, len(tr), 4):
            rr = [tr[i] for i in idx[begin:begin + 4]]
            opt.zero_grad(set_to_none=True); ls = []
            for r in rr:
                b = to_batch([r], a.mode, device); o = model(**b)
                coords = torch.from_numpy(labels[r['sample_id']][0]).to(device); mask = torch.from_numpy(labels[r['sample_id']][1]).to(device)
                loss = masked_dist_loss(o['logits'][0], o['eligible_pair_mask'][0], coords, mask, THRESHOLDS, o.get('contact_logits', [None])[0] if o.get('contact_logits') is not None else None)
                if not bool(torch.isfinite(loss)): raise FloatingPointError('non-finite train loss scheme=%s mode=%s seed=%d epoch=%d' % (a.scheme, a.mode, a.seed, epoch))
                (loss / 4).backward(); ls.append(float(loss.detach()))
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0); opt.step(); losses.append(float(np.mean(ls)))
        if epoch % 5 == 0 or epoch == a.budget:
            rows = eval_model(model, dv, labels, THRESHOLDS, CONTACT_BINS, a.mode, device); mm = format_metrics(rows)
            curve.append(dict(epoch=epoch, train_loss=float(np.mean(losses)), dev_macro_NLL=mm['macro_NLL'], dev_layers=mm['layers']))
            print('scheme=%s variant=%s mode=%s seed=%d epoch=%d/%d dev=%.6f' % (a.scheme, a.variant, a.mode, a.seed, epoch, a.budget, mm['macro_NLL']), flush=True)
    dev_rows = eval_model(model, dv, labels, THRESHOLDS, CONTACT_BINS, a.mode, device)
    fhs_rows = eval_model(model, fh, labels, THRESHOLDS, CONTACT_BINS, a.mode, device)
    meta = dict(variant=a.variant, mode=a.mode, seed=a.seed, budget=a.budget, device=a.device, params=params, base_params=base_params,
                train_manifest=str(a.train_manifest), train_n=len(train_ids), dev_manifest=str(a.dev_manifest), dev_n=len(dev_ids),
                fhs_manifest=str(a.fhs_manifest), fhs_n=len(fhs_ids),
                scheme=a.scheme, bins=BINS, thresholds=list(THRESHOLDS), threshold_count=len(THRESHOLDS), contact_bins=CONTACT_BINS,
                dropout=a.dropout, protocol=H((REV / 'ANALYSIS_PLAN_AMENDMENT_v4.md').read_bytes()),
                created=datetime.datetime.now().astimezone().isoformat(), runtime_seconds=time.time() - t0,
                torch=torch.__version__, cuda=torch.cuda.is_available())
    (out / 'run_meta.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
    (out / 'eval_dev.json').write_text(json.dumps(dict(per_protein=dev_rows, metrics=format_metrics(dev_rows)), ensure_ascii=False), encoding='utf-8')
    (out / 'eval_fhs.json').write_text(json.dumps(dict(per_protein=fhs_rows, metrics=format_metrics(fhs_rows)), ensure_ascii=False), encoding='utf-8')
    (out / 'train_curve.json').write_text(json.dumps(curve, indent=2), encoding='utf-8')
    torch.save(dict(model=model.state_dict(), variant=a.variant, mode=a.mode, seed=a.seed, budget=a.budget,
                    scheme=a.scheme, bins=BINS, thresholds=list(THRESHOLDS), contact_bins=CONTACT_BINS), out / 'checkpoint.pt')
    print('DONE scheme=%s mode=%s seed=%d budget=%d dev=%.6f FHS=%.6f params=%d sec=%.1f' % (
        a.scheme, a.mode, a.seed, a.budget, format_metrics(dev_rows)['macro_NLL'],
        format_metrics(fhs_rows)['macro_NLL'], params, time.time() - t0), flush=True)

if __name__ == '__main__':
    main()
