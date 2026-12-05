import csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-119-causal-drift');g=defaultdict(list)
keys=('network','index','mode','repeat')
for x in csv.DictReader((p/'blocks.csv').open()):g[tuple(x[k] for k in keys)].append(x)
features=('la','lp','la2','lp2','product','dla','dlp','cos','sin')
def matrix(rows):return np.array([[float(x[k]) for k in features+('target',)] for x in rows])
def fit(a,b,d):
 x,y=a[:,:d],a[:,-1];m=x.mean(0);s=np.maximum(x.std(0),1e-12)
 x=(x-m)/s
 beta=np.linalg.solve(x.T@x+np.eye(d),x.T@(y-y.mean()))
 return (b[:,:d]-m)/s@beta+y.mean(),beta
results=[];pred=[]
for key,test in g.items():
 net,i,mode,repeat=key
 train=g[net,i,mode,'3' if repeat=='1' else '1']
 a,b=matrix(train),matrix(test);base,_=fit(a,b,7);full,beta=fit(a,b,9)
 y=b[:,-1];e0=y-base;e1=y-full
 opp=b[:,7]<=-.7;aligned=b[:,7]>=.7
 def diff(e):return float(e[opp].mean()-e[aligned].mean()) if opp.any() and aligned.any() else None
 results.append(dict(zip(keys,key))|dict(n=len(y),mse_base=float(np.mean(e0**2)),mse_full=float(np.mean(e1**2)),cos_beta=float(beta[-2]),sin_beta=float(beta[-1]),n_opp=int(opp.sum()),n_aligned=int(aligned.sum()),residual_base=diff(e0),residual_full=diff(e1)))
 for x,u,v in zip(test,base,full):pred.append({k:x[k] for k in ('network','index','mode','repeat','leaf','parent','seed','block','target')}|dict(base=u,full=v))
assert len(results)==240 and len(pred)==171360
for name,rows in [('summary',results),('predictions',pred)]:
 with (p/f'{name}.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for i in ('5','20','95'):
 for mode in ('measured','raw'):
  for rep in ('1','3'):
   r=[x for x in results if x['index']==i and x['mode']==mode and x['repeat']==rep]
   improvement=[1-x['mse_full']/x['mse_base'] for x in r]
   print(i,mode,rep,'improved',sum(v>0 for v in improvement),'med',round(np.median(improvement),4),'neg cos',sum(x['cos_beta']<0 for x in r),'coef',round(np.median([x['cos_beta'] for x in r]),4),'resid',*[round(np.median([x[k] for x in r if x[k] is not None]),4) for k in ('residual_base','residual_full')])
