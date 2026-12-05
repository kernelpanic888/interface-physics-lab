import csv,gzip,json
from collections import defaultdict
from pathlib import Path
import numpy as np
from src.inspect_data import digest
out=Path('results/IPD-129-cycle-response');p=out/'blocks.csv.gz'
keys=('network','index','mode','repeat')
fields=tuple(f'{k}{j}' for k in ('a','b') for j in range(4))+('target','parent_next')
g=defaultdict(list)
with gzip.open(p,'rt') as f:
 for x in csv.DictReader(f):
  g[tuple(x[k] for k in keys)].append([float(x[k]) for k in fields])
g={k:np.array(v) for k,v in g.items()}
def fit(a,b,d):
 x,y=a[:,:d],a[:,-2];m=x.mean(0);s=np.maximum(x.std(0),1e-12);x=(x-m)/s
 beta=np.linalg.solve(x.T@x+np.eye(d),x.T@(y-y.mean()))
 return (b[:,:d]-m)/s@beta+y.mean()
def dot(a,b):
 return float(a@b/max(np.linalg.norm(a)*np.linalg.norm(b),1e-12))
res=[]
for key,b in g.items():
 net,i,mode,rep=key
 for sm in ('measured','raw'):
  a=g[net,i,sm,'3' if rep=='1' else '1']
  base,full=fit(a,b,4),fit(a,b,8);y,pn=b[:,-2],b[:,-1]
  res.append(dict(zip(keys,key))|dict(source=sm,n=len(y),base=float(np.mean((y-base)**2)),full=float(np.mean((y-full)**2)),observed_dot=dot(y,pn),base_dot=dot(base,pn),full_dot=dot(full,pn)))
assert len(res)==480
with (out/'summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=res[0]);w.writeheader();w.writerows(res)
(out/'block_hash.json').write_text(json.dumps({str(p):digest(p)},indent=2)+'\n')
for i in ('5','20','95'):
 for mode in ('measured','raw'):
  for rep in ('1','3'):
   z=[x for x in res if x['index']==i and x['mode']==mode and x['repeat']==rep]
   same=[x for x in z if x['source']==mode];cross={x['network']:x for x in z if x['source']!=mode}
   print(i,mode,rep,'gain',round(np.median([1-x['full']/x['base'] for x in same]),4),'positive',sum(x['full']<x['base'] for x in same),'obs/base/full/cross dots',*[round(np.median(v),4) for v in ([x['observed_dot'] for x in same],[x['base_dot'] for x in same],[x['full_dot'] for x in same],[x['full_dot'] for x in cross.values()])],'cross excess',round(np.median([cross[x['network']]['full']/x['full']-1 for x in same]),4))
