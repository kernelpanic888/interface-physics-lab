import csv,json
from pathlib import Path
from collections import defaultdict
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-143-ramp/phase.csv');q=Path('results/IPD-142-full-feedback/phase.csv')
out=Path('results/IPD-144-joint-state');out.mkdir(exist_ok=False)
fields=('core_order','leaf_core','half_margin','leaf_half','half_order','core_margin')
g=defaultdict(list)
for x in csv.DictReader(p.open()):g[x['network'],x['model'],int(x['index']),x['repeat']].append([float(x[k]) for k in fields])
actual={}
for x in csv.DictReader(q.open()):
 if x['network'] in ('R1','R11') and x['model']=='measured' and x['index']=='20':
  actual[x['network'],x['repeat']]=np.array([float(x[k]) for k in fields])
for n in ('R1','R11'):
 actual[n,'mean']=np.mean([actual[n,r] for r in ('1','3')],axis=0)
 for m in ('nominal','fixed','typical'):
  for i in range(101):g[n,m,i,'mean']=[np.mean(g[n,m,i,'1']+g[n,m,i,'3'],axis=0)]
rows=[];points=[]
for n in ('R1','R11'):
 for rep in ('1','3','mean'):
  a=actual[n,rep]
  for m in ('nominal','fixed','typical'):
   x=np.array([g[n,m,i,rep][0] for i in range(101)])
   dist=np.linalg.norm(x[:,:2]-a[:2],axis=1);nearest=int(np.argmin(dist));negative=x[:,2]<0
   for i,v in enumerate(x):points.append(dict(network=n,repeat=rep,model=m,index=i,core_distance=float(dist[i]),**dict(zip(fields,v)),**{'actual_'+k:float(t) for k,t in zip(fields,a)}))
   for ct in (.025,.05,.1):
    match=(abs(x[:,:2]-a[:2])<=ct).all(1)
    for ht in (.05,.1):
     joint=match&negative&(abs(x[:,2]-a[2])<=ht)
     rows.append(dict(network=n,repeat=rep,model=m,core_tol=ct,half_tol=ht,core_matches=int(match.sum()),negative_core_matches=int((match&negative).sum()),joint_matches=int(joint.sum()),joint_indices=' '.join(map(str,np.flatnonzero(joint))),nearest_core_index=nearest,nearest_core_distance=float(dist[nearest]),nearest_margin=float(x[nearest,2]),actual_margin=float(a[2]),actual_core=float(a[0]),actual_leaf_core=float(a[1]),negative_max_core=float(x[negative,0].max()) if negative.any() else None,negative_max_leaf_core=float(x[negative,1].max()) if negative.any() else None))
for name,r in [('summary',rows),('points',points)]:
 with (out/f'{name}.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
(out/'inputs.json').write_text(json.dumps({str(x):digest(x) for x in (p,q)},indent=2)+'\n')
assert len(rows)==108 and len(points)==1818
for x in rows:
 if x['core_tol']==.1 and x['half_tol']==.1:print(x)
