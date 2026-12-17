"""Check frozen Pair-track predictions against the independently packaged S3 summaries."""
import argparse
from pathlib import Path
from collections import defaultdict
from model import DATA, ROOT, BASE_THRESHOLDS, rows, load_model, dataset, to_batch, np, torch

bounds=np.array(BASE_THRESHOLDS,dtype='f8')
def map_pairs(xyz,mask):
 i,j=np.triu_indices(len(mask),4);ok=mask[i]&mask[j];i=i[ok];j=j[ok]
 pos=np.flatnonzero(mask);u,v=np.nonzero(pos[None,:]-pos[:,None]>=4)
 a,z=pos[u],pos[v];assert np.array_equal(a,i) and np.array_equal(z,j)
 t=torch.from_numpy(xyz);d=torch.linalg.vector_norm(t[i]-t[j],dim=-1).numpy()
 dx,dy,dz=(xyz[a]-xyz[z]).T;dd=np.hypot(np.hypot(dx,dy),dz)
 target=np.searchsorted(bounds,d,side='right')
 assert np.isfinite(d).all() and np.allclose(d,dd,rtol=0,atol=1e-10)
 assert np.array_equal(target,np.digitize(dd,bounds,right=False))
 return dict(pair=np.column_stack([i+1,j+1]).astype('<i4'),mask=mask,distance=d,bin=target.astype('u1'),seg=np.digitize(j-i,[12,24]).astype('u1'))

def layers(loss,seg):
 vals=[float(loss[seg==j].mean()) if (seg==j).any() else None for j in range(3)]
 return vals+[float(np.mean([x for x in vals if x is not None]))]

def arithmetic(z,b,seg,e):
 q=z-z.max(1,keepdims=True);lp=q-np.log(np.exp(q).sum(1,keepdims=True))
 loss=-lp[np.arange(len(z)),b]
 w=z.astype('f8');w-=w.max(1,keepdims=True);u=np.exp(w);den=u.sum(1)
 wide=np.log(den)-w[np.arange(len(z)),b]
 vals=layers(loss,seg);side=layers(wide,seg)
 assert np.isfinite(loss).all() and np.isfinite(wide).all()
 arr={'loss':loss}
 if e==20:arr['contact']=np.exp(w-np.log(den[:,None]))[:,:13].sum(1)
 return arr,vals,side

def bins(pc,d):
 assert pc.dtype==np.float64 and np.isfinite(pc).all() and pc.min()>=0 and pc.max()<=1+1e-14
 ind=np.clip(np.digitize(pc,np.linspace(0,1,11)[1:-1],right=False),0,9)
 return np.stack([np.bincount(ind,weights=t,minlength=10) for t in [None,pc,d<8.]])

@torch.no_grad()
def run(s3,device,full):
    groups,labels=dataset()
    records = {r['sample_id']:r for split in ['Holdout','FHS'] for r in groups[split]}
    reference=defaultdict(list)
    for t in rows(s3/'scores.csv'):
        if t['model']=='Pair-track':
            reference[t['train_n'],t['seed'],t['epoch'],t['input']].append(t)
    bins_ref=defaultdict(list)
    for t in rows(s3/'contact_bins.csv'):
        bins_ref[t['score_id']].append(t)
    assert len(reference)==24 and len(bins_ref)==3600
    for ws in rows(DATA/'models.csv'):
        if ws['model']=='base':
            load_model(ws,'cpu')
    print('Loaded and shape-checked 12 Base endpoints. Base statistics use archived scores in S3.',flush=True)
    cache={}
    checked=set()
    count=bad=bin_changes=0
    worst=pc_error=0.
    for ws in rows(DATA/'models.csv'):
        if ws['model']!='pairtrack':continue
        key=ws['train_n'],ws['seed'],ws['epoch'],('native' if ws['input']=='fullAA' else 'constant')
        net=load_model(ws,device)
        group=reference.pop(key)
        for t in group:
            sid=t['sample_id']
            if not full and sid.split('_')[0] not in ['8A9O','8TNC'] and sid not in ['PDB__1QGP__chA__b99308d69a9d','PDB__1AP5__chA__8a893351bd35']:continue
            assert t['score_id'] not in checked and records[sid]['split']==t['dataset']
            checked.add(t['score_id'])
            if sid not in cache:
                xyz,mask=labels[sid]
                cache[sid]=map_pairs(xyz,mask)
            g=cache[sid]
            i,j=(g['pair']-1).T
            out=net(**to_batch([records[sid]],ws['input'],device))
            z=out['logits'][0].cpu().numpy()[i,j]
            assert np.isfinite(z).all()
            arr,values,_=arithmetic(z,g['bin'],g['seg'],int(ws['epoch']))
            for field,val in zip(['short_nll','middle_nll','long_nll','nll'],values):
                if val is None:
                    assert t[field]==''
                    continue
                delta=abs(val-float(t[field]))
                worst=max(worst,delta)
                bad+=int(delta>2e-6)
            if t['dataset']=='Holdout' and ws['epoch']=='20':
                ref=sorted(bins_ref[t['score_id']],key=lambda x:int(x['bin']))
                assert len(ref)==10
                got=bins(arr['contact'],g['distance'])
                target=np.array([[float(q[f]) for q in ref] for f in ['pairs','probability_sum','contacts']])
                bin_changes+=int(np.any(got[[0,2]]!=target[[0,2]]))
                pc_error=max(pc_error,float(np.max(abs(got[1]-target[1]))))
                count+=1
        print(ws['file'],len(checked),'max abs loss error',worst,'bin count mismatches',bin_changes,'max sum error',pc_error,flush=True)
    assert not reference and len(checked)==(13344 if full else 72) and count==(3600 if full else 24)
    if bad or bin_changes or pc_error>2e-6:
        raise ValueError("Numerical differences. Compare runtime, hardware, band errors and contact-bin assignments.")
    print('PASS',len(checked),'Pair-track scores and',count*10,'contact-bin rows.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--s3',type=Path,default=ROOT.parent/'review'/'S3')
    p.add_argument('--device',choices=['cpu','cuda'],default='cuda')
    p.add_argument('--full',action='store_true')
    args=p.parse_args()
    run(args.s3,args.device,args.full)
