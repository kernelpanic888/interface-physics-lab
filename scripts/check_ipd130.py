import csv,gzip,json
from pathlib import Path
from collections import defaultdict
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-129-cycle-response/blocks.csv.gz');out=Path('results/IPD-130-free-recurrence');out.mkdir(exist_ok=False)
keys=('network','index','mode','repeat')
record=('leaf','parent','seed')
fields=tuple(f'{k}{j}' for k in ('a','b') for j in range(4))+('target','parent_next')
g=defaultdict(lambda:defaultdict(list))
with gzip.open(p,'rt') as f:
 for x in csv.DictReader(f):
  g[tuple(x[k] for k in keys)][tuple(x[k] for k in record)].append([int(x['cycle']),*[float(x[k]) for k in fields]])
g={k:{r:np.array(v) for r,v in z.items()} for k,z in g.items()}
def fit(a):
 x,y=a[:,1:9],a[:,9];m=x.mean(0);s=np.maximum(x.std(0),1e-12);x=(x-m)/s
 beta=np.linalg.solve(x.T@x+np.eye(8),x.T@(y-y.mean()))/s
 return beta,y.mean()-m@beta
t=np.arange(12)-5.5
par=(-1.)**np.arange(12);par-=t*(par@t)/(t@t);par/=np.linalg.norm(par)
def score(a):
 n=len(a)//12;v=a[:n*12].reshape(n,12);v=v-v.mean(1,keepdims=True);v-=np.outer(v@t/(t@t),t)
 return v@par/np.maximum(np.linalg.norm(v,axis=1),1e-12)
def dot(a,b):return float(a@b/max(np.linalg.norm(a)*np.linalg.norm(b),1e-12))
def occ(a,b):
 x,y=score(a),score(b);ok=(abs(x)>=.5)&(abs(y)>=.5)
 return float(np.mean(ok&(x*y<0))-np.mean(ok&(x*y>0))) if len(x) else None
res=[]
for key,recs in g.items():
 net,i,mode,rep=key
 for sm in ('measured','raw'):
  train=np.concatenate(list(g[net,i,sm,'3' if rep=='1' else '1'].values()))
  beta,intercept=fit(train)
  comp=np.zeros((4,4));comp[0]=beta[:4];comp[1:,:-1]=np.eye(3)
  rho=float(max(abs(np.linalg.eigvals(comp))))
  for rk,v in recs.items():
   splits=np.split(v,np.where(np.diff(v[:,0])!=1)[0]+1)
   for j,z in enumerate(splits):
    hist=z[0,1:5].copy();pred=np.empty(len(z));failed=False
    for k,row in enumerate(z):
     x=intercept+hist@beta[:4]+row[5:9]@beta[4:]
     if not np.isfinite(x) or abs(x)>1e6:failed=True;break
     pred[k]=x;hist[1:]=hist[:-1];hist[0]=x
    y,pn=z[:,9],z[:,10]
    res.append(dict(zip(keys+record,key+rk))|dict(source=sm,segment=j,n=len(z),rho=rho,failed=int(failed),observed_dot=dot(y,pn),observed_occ=occ(y,pn),pred_dot=None if failed else dot(pred,pn),pred_occ=None if failed else occ(pred,pn),mse=None if failed else float(np.mean((pred-y)**2))))
with (out/'metrics.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=res[0]);w.writeheader();w.writerows(res)
(out/'inputs.json').write_text(json.dumps({str(p):digest(p)},indent=2)+'\n')
print('segments',len(res),'failed',sum(x['failed'] for x in res),'samples',sum(x['n'] for x in res))
for i in ('5','20','95'):
 for mode in ('measured','raw'):
  for rep in ('1','3'):
   for sm in ('measured','raw'):
    z=[x for x in res if x['index']==i and x['mode']==mode and x['repeat']==rep and x['source']==sm and not x['failed'] and x['observed_occ'] is not None]
    nets=defaultdict(list)
    for x in z:nets[x['network']].append([x[k] for k in ('observed_dot','pred_dot','observed_occ','pred_occ','mse','rho')])
    print(i,mode,rep,sm,len(z),len(nets),np.round(np.median([np.median(v,axis=0) for v in nets.values()],axis=0),4) if nets else None)
