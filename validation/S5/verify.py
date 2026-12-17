"""Offline validation of input arrays and replay from frozen search decisions."""
from pathlib import Path
from hashlib import sha256
from collections import Counter, defaultdict
import csv
import numpy as np

if not __debug__:
    raise RuntimeError('Use Python without -O')
root=Path(__file__).resolve().parent
def sha(s):
    return sha256(s if isinstance(s,bytes) else s.encode()).hexdigest()
def records(name):
    with (root/'data'/name).open(encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)
def training(train):
    pool={r['sample_id']:r['cluster'] for r in records('pool.csv')}
    assert len(pool)==5815
    reject=set()
    adjacent=defaultdict(set)
    repeats=[]
    for row in records('hits.csv'):
        u,v=row['query'],row['target']
        assert u in pool
        if row['stage']=='self':
            adjacent[u].add(v)
            adjacent[v].add(u)
        elif row['stage']=='recheck':
            repeats.append((u,v))
        else:
            reject.add(u)
    taken=set()
    clusters=set()
    ranked=[]
    for seq in sorted(pool,key=sha):
        if seq in reject or pool[seq] in clusters or adjacent[seq]&taken:
            continue
        ranked.append(seq)
        taken.add(seq)
        clusters.add(pool[seq])
    assert len(reject)==300 and len(ranked)==929
    assert len(repeats)==1
    u,v=repeats[0]
    earlier,later=sorted((u,v),key=ranked.index)
    assert '2CSZ' in earlier and '1WEQ' in later and '3UT7' in ranked[512]
    original=ranked[:512]
    assert later in original and earlier in original and not adjacent[ranked[512]]&set(original)
    revised=[sid for sid in original if sid!=later]+[ranked[512]]
    assert [r['sample_id'] for r in train[1024:]]==revised
    assert len({r['cluster'] for r in train})==1536
    print('PASS 5815 candidates, 929 ranked, 512 additions including the replacement.')
def holdout(test):
    entries=list(records('screen.csv'))
    assert len(entries)==9745 and len({v['pdb'] for v in entries})==9745
    eligible=[v for v in entries if v['reason'] in ['cluster_member','selected','excess']]
    assert len(eligible)==447
    def rank(v):
        return (int(v['tier']),v['group']=='history',
                -int(v['initial_release_date'][:4]) if v['group']=='history' else 0,v['ranksha'])
    edges=list(records('links.csv'))
    def merge(subset):
        parent={v['pdb']:v['pdb'] for v in subset}
        def find(a):
            while parent[a]!=a:
                a=parent[a]
            return a
        for edge in edges:
            u,v=edge['a'],edge['b']
            if u in parent and v in parent:
                parent[find(v)]=find(u)
        groups=defaultdict(list)
        for v in subset:
            groups[find(v['pdb'])].append(v)
        return list(groups.values())
    groups=merge(eligible)
    assert len(groups)==331
    chosen=[]
    for group in groups:
        rep=min(group,key=rank)
        cid=min(v['ranksha'] for v in group)
        assert all(v['representative']==rep['pdb'] and v['cluster']==cid for v in group)
        chosen.append(rep)
    keep=sorted(chosen,key=rank)[:300]
    assert {v['pdb'] for v in keep}=={v['pdb'] for v in test}
    assert Counter(v['group'] for v in keep)=={'new':16,'history':284}
    assert all(v['reason']=='selected' for v in keep)
    assert len({v['cluster'] for v in test})==300
    assert {sha(v['pdb']+':'+v['chain']) for v in test}=={v['ranksha'] for v in keep}
    print('PASS 9745 screened, 447 eligible, 331 components, 300 representatives.')
def check():
    for entry in (root/'SHA256SUMS.txt').read_text('utf8').splitlines():
        digest,name=entry.split('  ',1)
        obj=(root/name).resolve()
        assert root in obj.parents and sha(obj.read_bytes())==digest,name
    chains=list(records('chains.csv'))
    assert len({v['sample_id'] for v in chains})==len(chains)==2414
    assert Counter(v['split'] for v in chains)=={'train':1536,'dev':66,'FHS':512,'Holdout':300}
    ca=np.load(root/'data'/'ca.npy',allow_pickle=False)
    offset=0
    for row in chains:
        s=row['sequence']
        assert offset==int(row['offset']) and len(s)==int(row['length']) and sha(s)==row['sequence_sha256']
        block=ca[offset:offset+len(s)]
        valid=np.isfinite(block).all(1)
        assert np.isnan(block[~valid]).all() and valid.sum()==int(row['resolved'])
        assert sha(block[valid].astype('<f8').tobytes())==row['ca_sha256']
        offset+=len(s)
    assert ca.shape==(offset,3)
    inventory=list(records('models.csv'))
    assert len(inventory)==len({row['file'] for row in inventory})==36
    for v in inventory:
        with np.load(root/'weights'/v['file'],allow_pickle=False) as z:
            assert sum(z[k].size for k in z.files)==(203597 if v['model']=='pairtrack' else 88362)
    print('PASS',len(chains),'chains,',offset,'positions,',len(inventory),'models.')
    training([v for v in chains if v['split']=='train'])
    holdout([v for v in chains if v['split']=='Holdout'])
if __name__=='__main__':
    check()
