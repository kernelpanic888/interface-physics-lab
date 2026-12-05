import csv,json
from pathlib import Path
from collections import defaultdict
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-121-phase-prediction/blocks.csv');out=Path('results/IPD-124-core-response')
features=('cos','sin','prev_cos','prev_sin','la','lp','dla','dlp','cc','cs','cla','clp')
g=defaultdict(list)
for x in csv.DictReader(p.open()):g[tuple(x[k] for k in ('network','index','mode','repeat'))].append([float(x[f]) for f in features])
rows=[]
for k,b in g.items():
 net,i,mode,rep=k
 if mode!='measured':continue
 a=np.array(g[net,i,'raw','3' if rep=='1' else '1']);b=np.array(b)
 lo,hi=np.quantile(a,[.01,.99],axis=0);ok=(b>=lo)&(b<=hi)
 z=dict(network=net,index=i,repeat=rep,n=len(b),full=float(ok.all(1).mean()))
 for j,f in enumerate(features):
  z[f]=float(ok[:,j].mean())
  if j>=8:z['without_'+f]=float(np.delete(ok,j,axis=1).all(1).mean())
 rows.append(z)
assert len(rows)==120
with (out/'overlap.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'feature_input.json').write_text(json.dumps({str(p):digest(p)},indent=2)+'\n')
for i in ('5','20','95'):
 z=[x for x in rows if x['index']==i]
 print(i,{k:round(np.median([x[k] for x in z]),3) for k in ('full','cc','cs','cla','clp','without_cc','without_cs','without_cla','without_clp')})
