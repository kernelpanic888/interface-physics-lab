import csv,gzip,json
from collections import defaultdict
from pathlib import Path
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-121-phase-prediction/blocks.csv')
out=Path('results/IPD-122-nonlinear-transfer');out.mkdir(exist_ok=False)
g=defaultdict(list)
keys=('network','index','mode','repeat')
features=('cos','sin','prev_cos','prev_sin','la','lp','dla','dlp','cc','cs','cla','clp')
for x in csv.DictReader(p.open()):g[tuple(x[k] for k in keys)].append(x)
mat={k:np.array([[float(x[f]) for f in features+('target1','target3')] for x in v]) for k,v in g.items()}
def fit(a,b,d):
 x,z=a[:,:d],b[:,:d];m=x.mean(0);s=np.maximum(x.std(0),1e-8)
 x,z=(x-m)/s,(z-m)/s
 q,r=np.triu_indices(d)
 x=np.column_stack((x,x[:,q]*x[:,r]));z=np.column_stack((z,z[:,q]*z[:,r]))
 m=x.mean(0);s=np.maximum(x.std(0),1e-8);x,z=(x-m)/s,(z-m)/s
 y=a[:,-2:];beta=np.linalg.solve(x.T@x+10*np.eye(x.shape[1]),x.T@(y-y.mean(0)))
 return z@beta+y.mean(0)
res=[]
with gzip.open(out/'predictions.csv.gz','wt') as f:
 fields=(*keys,'source_mode','leaf','parent','seed','block','horizon','target','history','amplitude','core')
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
 for key,b in mat.items():
  net,i,mode,rep=key
  for smode in ('measured','raw'):
   a=mat[net,i,smode,'3' if rep=='1' else '1']
   pred=[fit(a,b,d) for d in (4,8,12)]
   lo,hi=np.quantile(a[:,:12],[.01,.99],axis=0)
   overlap=(b[:,:12]>=lo)&(b[:,:12]<=hi)
   for j,h in enumerate((1,3)):
    y=b[:,-2+j]
    r=dict(zip(keys,key))|dict(source_mode=smode,horizon=h,n=len(y),history_overlap=float(np.mean(overlap[:,:4].all(1))),core_overlap=float(np.mean(overlap[:,8:12].all(1))))
    names=('history','amplitude','core')
    r.update({name:float(np.mean((y-v[:,j])**2)) for name,v in zip(names,pred)});res.append(r)
    for k,x in enumerate(g[key]):
     w.writerow({f:x[f] for f in (*keys,'leaf','parent','seed','block')}|dict(source_mode=smode,horizon=h,target=y[k])|{name:v[k,j] for name,v in zip(names,pred)})
assert len(res)==960
with (out/'summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=res[0]);w.writeheader();w.writerows(res)
(out/'inputs.json').write_text(json.dumps({str(p):digest(p)},indent=2)+'\n')
for mode in ('measured','raw'):
 for rep in ('1','3'):
  for h in (1,3):
   z=[x for x in res if x['index']=='20' and x['mode']==mode and x['repeat']==rep and x['horizon']==h]
   same=[x for x in z if x['source_mode']==mode];cross=[x for x in z if x['source_mode']!=mode]
   c={x['network']:x for x in cross}
   print(mode,rep,h,'core gain',round(np.median([1-x['core']/x['amplitude'] for x in same]),4),'positive',sum(x['core']<x['amplitude'] for x in same),'cross extra MSE',round(np.median([c[x['network']]['core']/x['core']-1 for x in same]),3),'core overlap',round(np.median([x['core_overlap'] for x in same]),3),round(np.median([x['core_overlap'] for x in cross]),3))
