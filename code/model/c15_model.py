"""Single-sequence CA pair logits. No coordinate output or target arguments."""
import math
import torch
from torch import nn
THRESHOLDS=tuple([2+.5*i for i in range(37)]+list(range(21,41))+list(range(42,81,2))+list(range(84,129,4)))
assert len(THRESHOLDS)==89
def sequence_masks(tokens,sequence_lengths,chain_boundaries,attention_mask):
 if tokens.dtype!=torch.long or sequence_lengths.dtype!=torch.long or chain_boundaries.dtype!=torch.long or attention_mask.dtype!=torch.bool:raise ValueError('PURE_SEQUENCE_DTYPE')
 if tokens.ndim!=2 or sequence_lengths.shape!=(tokens.shape[0],) or attention_mask.shape!=tokens.shape:raise ValueError('PURE_SEQUENCE_SHAPE')
 b,n=tokens.shape
 if n>256 or torch.any(sequence_lengths<1) or torch.any(sequence_lengths>n) or int(sequence_lengths.max())!=n:raise ValueError('LENGTH_RANGE_NO_TRUNCATION')
 valid=torch.arange(n,device=tokens.device)[None,:]<sequence_lengths[:,None]
 if not torch.equal(valid,attention_mask):raise ValueError('ATTENTION_IS_SEQUENCE_ONLY')
 if torch.any(tokens[~valid]!=0) or torch.any(tokens[valid]<1) or torch.any(tokens[valid]>20):raise ValueError('ILLEGAL_TOKEN_PAD')
 if chain_boundaries.ndim!=2 or chain_boundaries.shape[1]!=3 or torch.any(chain_boundaries[:,0]<0) or torch.any(chain_boundaries[:,0]>=b):raise ValueError('CHAIN_BOUNDARIES')
 starts=torch.zeros_like(tokens);chains=torch.full_like(tokens,-1)
 for k,length in enumerate(sequence_lengths.tolist()):
  end=0
  for c,(a,z) in enumerate(chain_boundaries[chain_boundaries[:,0]==k,1:].tolist()):
   if a!=end or not a<z<=length:raise ValueError('CHAIN_PARTITION')
   starts[k,a]=1;chains[k,a:z]=c;end=z
  if end!=length:raise ValueError('INCOMPLETE_CHAINS')
 sep=(torch.arange(n,device=tokens.device)[:,None]-torch.arange(n,device=tokens.device)[None,:]).abs();same=chains[:,:,None]==chains[:,None,:];eligible=valid[:,:,None]&valid[:,None,:]&same&(sep[None]>=4)
 return valid,starts,sep,same,eligible
class SequencePairDistance(nn.Module):
 def __init__(self,chunk_size=32):
  super().__init__();self.chunk_size=chunk_size;d=64;self.tokens=nn.Embedding(21,d,padding_idx=0);self.chain_start=nn.Embedding(2,d)
  self.layers=nn.ModuleList([nn.TransformerEncoderLayer(d_model=d,nhead=4,dim_feedforward=128,dropout=0.,activation='gelu',batch_first=True,norm_first=True) for _ in range(2)]);self.norm=nn.LayerNorm(d)
  p=torch.arange(256,dtype=torch.float32)[:,None];f=torch.exp(torch.arange(0,d,2,dtype=torch.float32)*(-math.log(10000.)/d));pe=torch.zeros(256,d);pe[:,0::2]=torch.sin(p*f);pe[:,1::2]=torch.cos(p*f);self.register_buffer('position_encoding',pe,persistent=False)
  self.sep_embedding=nn.Embedding(33,16);self.pair_head=nn.Sequential(nn.Linear(209,64),nn.GELU(),nn.Linear(64,90))
 def forward(self,*,tokens,sequence_lengths,chain_boundaries,attention_mask):
  valid,starts,sep,same,eligible=sequence_masks(tokens,sequence_lengths,chain_boundaries,attention_mask);b,n=tokens.shape
  x=(self.tokens(tokens)+self.chain_start(starts)+self.position_encoding[:n][None])*valid[:,:,None]
  for layer in self.layers:x=layer(x,src_key_padding_mask=~valid)
  h=self.norm(x)*valid[:,:,None];out=[]
  for a in range(0,n,self.chunk_size):
   z=min(a+self.chunk_size,n);u=h[:,a:z,None,:];v=h[:,None,:,:];features=torch.cat([u+v,(u-v).abs(),u*v,self.sep_embedding(sep[a:z].clamp(max=32))[None].expand(b,-1,-1,-1),same[:,a:z,:,None].to(h.dtype)],dim=-1);out.append(self.pair_head(features))
  logits=torch.cat(out,dim=1);logits=(logits+logits.transpose(1,2))*.5;logits=logits.masked_fill(~eligible[:,:,:,None],0.)
  if logits.dtype!=torch.float32 or not torch.isfinite(logits).all():raise ValueError('NONFINITE_OR_DTYPE_LOGITS')
  return dict(logits=logits,eligible_pair_mask=eligible)
