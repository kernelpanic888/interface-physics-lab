import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
p=Path('results/IPD-121-phase-prediction')
g=defaultdict(list)
keys=('network','index','mode','repeat')
for x in csv.DictReader((p/'blocks.csv').open()):g[tuple(x[k] for k in keys)].append(x)
features=('cos','sin','prev_cos','prev_sin','la','lp','dla','dlp','cc','cs','cla','clp')
def matrix(rows,h):return np.array([[float(x[k]) for k in features+(f'target{h}',)] for x in rows])
def fit(a,b,d):
 x,y=a[:,:d],a[:,-1];m=x.mean(0);s=np.maximum(x.std(0),1e-12);x=(x-m)/s
 beta=np.linalg.solve(x.T@x+np.eye(d),x.T@(y-y.mean()))
 return (b[:,:d]-m)/s@beta+y.mean()
results=[];pred=[]
for key,test in g.items():
 net,i,mode,rep=key
 train=g[net,i,mode,'3' if rep=='1' else '1']
 for h in (1,3):
  a,b=matrix(train,h),matrix(test,h)
  y=b[:,-1]; preds=[b[:,0]]+[fit(a,b,d) for d in (4,8,12)]
  names=('persistence','history','amplitude','core')
  results.append(dict(zip(keys,key))|dict(horizon=h,n=len(y))|{name:float(np.mean((y-v)**2)) for name,v in zip(names,preds)})
  for x,t,*v in zip(test,y,*preds):pred.append({k:x[k] for k in ('network','index','mode','repeat','leaf','parent','seed','block')}|dict(horizon=h,target=t)|dict(zip(names,v)))
assert len(results)==480 and len(pred)==332640
for name,rows in [('summary',results),('predictions',pred)]:
 with (p/f'{name}.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for i in ('5','20','95'):
 for mode in ('measured','raw'):
  for rep in ('1','3'):
   for h in (1,3):
    z=[x for x in results if x['index']==i and x['mode']==mode and x['repeat']==rep and x['horizon']==h]
    vals=[]
    for a,b in zip(('persistence','history','amplitude'),('history','amplitude','core')):
     v=[1-x[b]/max(x[a],1e-15) for x in z];vals +=[sum(t>0 for t in v),round(np.median(v),4)]
    print(i,mode,rep,h,*vals)
