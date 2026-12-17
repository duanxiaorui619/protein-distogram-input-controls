"""Recalculate the endpoints and calibration from saved summaries. Read-only."""
import csv, sys
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parent
def load(name):
    with (root / (name + '.csv')).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def check(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=2e-11)
def require(ok):
    if not ok:
        raise ValueError('Inconsistent sample, run or bin keys')
def mean_columns(r):
    return [float(r[k]) for k in ('short_nll','middle_nll','long_nll') if r[k]]
def boot(values, clusters, seed):
    # All contrasts share the same row of resampled cluster indices.
    ids, inv = np.unique(clusters,return_inverse=True)
    counts = np.bincount(inv)
    totals = np.column_stack([np.bincount(inv,weights=x) for x in values.T])
    rng = np.random.Generator(np.random.PCG64(seed))
    # Process 200 resamples at a time to bound memory.
    pieces=[]
    for _ in range(50):
        take = rng.integers(0,len(ids),size=(200,len(ids)))
        pieces.append(totals[take].sum(1) / counts[take].sum(1)[:,None])
    return np.quantile(np.concatenate(pieces),[.025,.975],axis=0,method='linear').T
samples=load('samples')
info={r['sample_id']:r for r in samples}
require(len(info)==len(samples)==812)
members=load('membership')
require([sum(r['segment']==s for r in members) for s in ('core','added','dev')]==[1024,512,66])
scores=load('scores')
require(len(scores)==len({r['score_id'] for r in scores})==19488)
seeds=['20261023','20261024','20261025']
def key(r):
    return (r['dataset'],r['model'],r['train_n'],r['sample_id'],r['seed'],r['epoch'],r['input'])
indexed={}
for r in scores:
    require(key(r) not in indexed and info[r['sample_id']]['dataset']==r['dataset'])
    for k in ('short','middle','long'):
        require(bool(r[k+'_nll'])==(int(info[r['sample_id']][k+'_n'])>0))
    v=np.mean(mean_columns(r))
    indexed[key(r)]=v
check(list(indexed.values()),[float(r['nll']) for r in scores])
ref=load('intervals')
est={}
earlier=None
for dataset,model,size in [('FHS','Pair-track','1024'),('FHS','Base','1024'),
                           ('Holdout','Pair-track','1024'),('Holdout','Pair-track','1536')]:
    keys=sorted((s for s in info if info[s]['dataset']==dataset),key=lambda s:(info[s]['cluster'],s))
    groups=[info[s]['cluster'] for s in keys]
    require((len(keys),len(set(groups)))==((512,223) if dataset=='FHS' else (300,300)))
    a=np.array([[[[indexed[dataset,model,size,s,j,e,x] for x in ('native','constant')]
                   for e in ('20','40')] for j in seeds] for s in keys])
    delta=a[:,:,:,1]-a[:,:,:,0]
    D=delta[:,:,1]-delta[:,:,0]
    data=np.column_stack([delta.mean(1),D.mean(1)])
    names=['E20','E40','D']
    print(dataset,model,size,'  E20, E40, D (nats) and D -/0/+')
    for j,seed in enumerate(seeds+['mean']):
        ar=data if j==3 else np.column_stack([delta[:,j,:],D[:,j]])
        d=ar[:,2]
        print(' ',seed,*(format(x,'+.6f') for x in ar.mean(0)),
              *(int((np.sign(d)==v).sum()) for v in (-1,0,1)))
    if dataset=='Holdout':
        if size=='1024':
            earlier=data[:,2].copy()
        else:
            data=np.column_stack([data,data[:,2]-earlier])
            names.append('D_gap')
        for r in load('strata'):
            if r['train_n']!=size: continue
            g=r['subgroup']
            keep=[info[s]['release_group']==g if g in ('new','history') else
                  ((float(info[s]['resolution'])<=2.5)==(g=='(0,2.5]')) for s in keys]
            require(sum(keep)==int(r['chains']))
            if any(keep):
                check(data[keep,:3].mean(0),[float(r[k]) for k in names[:3]])
            else:
                require(not any(r[k] for k in names[:3]))
    cache={}
    for i,name in enumerate(names):
        seed=20261215 if dataset=='Holdout' else (20261107 if name=='E20' else 20261111)
        if seed not in cache: cache[seed]=boot(data,groups,seed)
        v=[data[:,i].mean(),*cache[seed][i]]
        row,=[r for r in ref if (r['dataset'],r['model'],r['train_n'],r['contrast'])==(dataset,model,size,name)]
        require(int(row['rng'])==seed)
        check(v,[float(row[k]) for k in ('estimate','low95','high95')])
        est[dataset,model,size,name]=v
        print(' ',name,'%.5f [%.5f, %.5f]'%tuple(v))
require(len(est)==len(ref)==13)
# Bins are summed before the absolute error for the pooled rule only.
bins={}
for r in load('contact_bins'):
    block=bins.setdefault(r['score_id'],np.full((10,3),np.nan))
    i=int(r['bin'])
    require(0<=i<10 and np.isnan(block[i,0]))
    block[i]=[float(r[t]) for t in ('pairs','probability_sum','contacts')]
cells={}
for r in scores:
    if r['dataset']!='Holdout' or r['epoch']!='20': continue
    block=bins.pop(r['score_id'])
    sm=info[r['sample_id']]
    require(np.isfinite(block).all() and (block>=0).all() and (block[:,1:]<=block[:,0,None]).all())
    require(block[:,0].sum()==sum(int(sm[k+'_n']) for k in ('short','middle','long')))
    cells.setdefault((r['train_n'],r['seed'],r['input']),[]).append(block)
require(not bins and len(cells)==12)
answers={}
for size in ('1024','1536'):
    for method in ('pooled','protein'):
        for seed in seeds:
            e=[]
            for inp in ('native','constant'):
                a=np.array(cells[size,seed,inp])
                require(a.shape==(300,10,3) and a[:,:,0].sum()==3620632)
                if method=='pooled': a=a.sum(0,keepdims=True)
                e.append((np.abs(a[:,:,1]-a[:,:,2]).sum(1)/a[:,:,0].sum(1)).mean())
            answers[size,seed,method]=np.array(e+[e[1]-e[0]])
        avg=np.mean([answers[size,j,method] for j in seeds],axis=0)
        answers[size,'mean',method]=avg
        print('ECE',size,method,'native %.6f  constant %.6f  difference %+.6f'%tuple(avg))
for r in load('calibration'):
    check(answers.pop((r['train_n'],r['seed'],r['aggregation'])),[float(r[k]) for k in ('native','constant','difference')])
require(not answers)
print('PASS: 19488 scores, 13 intervals, 8 subgroup rows, 16 calibration rows.')
