"""Read-only integrity and content checks for revised table and figure data."""
import csv
import statistics as stats
from pathlib import Path

base=Path(__file__).resolve().parent
def read(name):
    with (base/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def require(test,message):
    if not test: raise ValueError(message)
files=read('FILES.csv')
dictionary=read('FIELDS.csv')
data_paths=set()
for meta in files:
    name=meta['path']
    require((base/name).is_file(),name)
    if not meta['records']: continue
    r=read(name)
    data_paths.add(name)
    require(len(r)==int(meta['records']),name)
    require(list(r[0])==[z['field'] for z in dictionary if z['path']==name],name+' header')
    require(len(set(tuple(y[k] for k in meta['key'].split()) for y in r))==len(r),name+' key')
    require(all(None not in row and None not in row.values() for row in r),name+' shape')
require(len(data_paths)==61,'expected 51 table panels and 10 plot files')
def fig(n):
    return read('figures/Figure'+n+'.csv')
def near(a,b,tol=1e-11):
    require(abs(a-b)<tol,str((a,b)))
def number(t):
    return float(t.replace('−','-').replace(',',''))
r=fig('2')
t2=read('tables/Table2.csv')
for i,f in enumerate(r):
    require(t2[i]['Test set']==f['set'],'dataset')
    near(number(t2[i]['Contrast']),number(f['estimate']),.0000051)
    for k,l in zip(['low95','high95'],t2[i]['95% interval'].strip('[]').split(', ')):
        near(number(f[k]),number(l),.0000051)
for label,n,negative in [('FHS-512',512,248),('Holdout',300,150)]:
    values=[number(d['D_nats']) for d in fig('3_AB') if d['set']==label]
    require(len(values)==n and sum(v<0 for v in values)==negative,label)
    v=stats.mean(values)
    near(v,number(next(a['estimate'] for a in r if a['set']==label and a['endpoint']=='change')))
    near(v,stats.mean(number(a['D_nats']) for a in fig('3_C') if a['set']==label))
    print(label,n,'declines',negative,'mean D',round(v,5))
for row in fig('S3_intervals'):
    for name,tol in [('S2',1e-12),('S3_points',1e-8)]:
        obs=[number(a['mean_difference']) for a in fig(name) if a['family']==row['family']]
        require(len(obs)==(int(row['n']) if name=='S2' else 3),name)
        near(stats.mean(obs),number(row['mean']),tol)
require(sum(int(v['affected'])*(43 if v['protein']=='Other 43' else 1) for v in fig('S4'))==90,'S4')
require([int(v['matched']) for v in fig('S5')]==[6,7,11,11],'S5')
require(len(fig('S6'))==8 and min(int(v['sumQ']) for v in fig('S6'))==374,'S6')
a=fig('S7')
require(len(a)==2016 and sum(float(v['abs_delta'])>1e-9 for v in a)==1547,'S7')
require(sum(float(v['abs_delta'])==0 for v in a)==151,'S7 zero count')
print('PASS S4: 51 table panels, 10 figure input files and selected cross-checks.')
