import csv,gzip,json
from pathlib import Path
from collections import defaultdict
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-121-phase-prediction/blocks.csv')
q=Path('results/IPD-122-nonlinear-transfer/predictions.csv.gz')
out=Path('results/IPD-123-support');out.mkdir(exist_ok=False)
keys=('network','index','mode','repeat')
rowkeys=('leaf','parent','seed','block')
features=('cos','sin','prev_cos','prev_sin','la','lp','dla','dlp','cc','cs','cla','clp')
g=defaultdict(list)
for x in csv.DictReader(p.open()):g[tuple(x[k] for k in keys)].append(x)
mat={k:np.array([[float(x[f]) for f in features] for x in v]) for k,v in g.items()}
mask={}
for key,b in mat.items():
 net,i,mode,rep=key;tr='3' if rep=='1' else '1'
 a,c=[mat[net,i,m,tr] for m in ('measured','raw')]
 alo,ahi=np.quantile(a,[.01,.99],axis=0);clo,chi=np.quantile(c,[.01,.99],axis=0)
 ok=(b>=np.maximum(alo,clo))&(b<=np.minimum(ahi,chi))
 for x,v in zip(g[key],ok):mask[key+tuple(x[k] for k in rowkeys)]=(True,bool(v[:4].all()),bool(v.all()))
acc=defaultdict(lambda:np.zeros(4))
n=0
with gzip.open(q,'rt') as f:
 for x in csv.DictReader(f):
  key=tuple(x[k] for k in keys);mm=mask[key+tuple(x[k] for k in rowkeys)]
  err=[(float(x['target'])-float(x[k]))**2 for k in ('history','amplitude','core')]
  for label,ok in zip(('all','history_common','full_common'),mm):
   v=acc[key+(x['source_mode'],x['horizon'],label)]
   if ok:v+=np.array([1,*err])
  n+=1
assert n==665280 and len(acc)==2880
rows=[]
for k,v in acc.items():
 rows.append(dict(zip(keys+('source_mode','horizon','subset'),k))|dict(n=int(v[0]),history=v[1]/v[0] if v[0] else None,amplitude=v[2]/v[0] if v[0] else None,core=v[3]/v[0] if v[0] else None))
with (out/'summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps({str(x):digest(x) for x in (p,q)},indent=2)+'\n')
for mode in ('measured','raw'):
 for rep in ('1','3'):
  for h in ('1','3'):
   for subset in ('all','history_common','full_common'):
    z=[x for x in rows if x['index']=='20' and x['mode']==mode and x['repeat']==rep and x['horizon']==h and x['subset']==subset]
    same=[x for x in z if x['source_mode']==mode];cross={x['network']:x for x in z if x['source_mode']!=mode}
    assert all(x['n']==cross[x['network']]['n'] for x in same)
    zz=[x for x in same if x['n']>0]
    print(mode,rep,h,subset,len(zz),round(np.median([x['n']/(462 if mode=='measured' else 924) for x in same]),3),*[round(np.median([cross[x['network']][m]/max(x[m],1e-15)-1 for x in zz]),3) if zz else None for m in ('history','core')])
