import csv,json
from collections import defaultdict
from pathlib import Path
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-121-phase-prediction/blocks.csv');q=Path('results/IPD-124-core-response/blocks.csv')
out=Path('results/IPD-125-core-centering');out.mkdir(exist_ok=False)
keys=('network','index','mode','repeat')
record=('network','index','mode','repeat','leaf','parent','seed')
features=('cos','sin','prev_cos','prev_sin','la','lp','dla','dlp','cc','cs','cla','clp','target1','target3')
ph={tuple(x[k] for k in record):float(x['prefix_phase']) for x in csv.DictReader(q.open())}
g=defaultdict(list);gc=defaultdict(list)
for x in csv.DictReader(p.open()):
 key=tuple(x[k] for k in keys);v=np.array([float(x[f]) for f in features]);g[key].append(v)
 w=v.copy();z=complex(v[8],v[9])*np.exp(-1j*ph[tuple(x[k] for k in record)]);w[8:10]=z.real,z.imag
 assert np.isclose(np.linalg.norm(v[8:10]),np.linalg.norm(w[8:10]))
 gc[key].append(w)
g={k:np.array(v) for k,v in g.items()};gc={k:np.array(v) for k,v in gc.items()}
def fit(a,b):
 x,y=a[:,:12],a[:,-2:];m=x.mean(0);s=np.maximum(x.std(0),1e-12);x=(x-m)/s
 beta=np.linalg.solve(x.T@x+np.eye(12),x.T@(y-y.mean(0)))
 return (b[:,:12]-m)/s@beta+y.mean(0)
res=[]
for k,b in g.items():
 net,i,mode,rep=k;tr='3' if rep=='1' else '1'
 for sm in ('measured','raw'):
  sk=net,i,sm,tr
  a=g[sk];ac=gc[sk];bc=gc[k]
  base=fit(a,b);center=fit(ac,bc)
  def overlap(a,b):
   lo,hi=np.quantile(a[:,8:12],[.01,.99],axis=0)
   return float(((b[:,8:12]>=lo)&(b[:,8:12]<=hi)).all(1).mean())
  for j,h in enumerate((1,3)):
   y=b[:,-2+j]
   res.append(dict(zip(keys,k))|dict(source=sm,horizon=h,n=len(y),base=float(np.mean((y-base[:,j])**2)),center=float(np.mean((y-center[:,j])**2)),overlap_base=overlap(a,b),overlap_center=overlap(ac,bc)))
assert len(res)==960
with (out/'summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=res[0]);w.writeheader();w.writerows(res)
(out/'inputs.json').write_text(json.dumps({str(x):digest(x) for x in (p,q)},indent=2)+'\n')
for i in ('5','20','95'):
 for mode in ('measured','raw'):
  for rep in ('1','3'):
   z=[x for x in res if x['index']==i and x['mode']==mode and x['repeat']==rep and x['horizon']==1]
   for same in (True,False):
    r=[x for x in z if (x['source']==mode)==same]
    gain=[1-x['center']/max(x['base'],1e-15) for x in r]
    print(i,mode,rep,same,'gain',round(np.median(gain),3),sum(v>0 for v in gain),'overlap',*[round(np.median([x[k] for x in r]),3) for k in ('overlap_base','overlap_center')])
