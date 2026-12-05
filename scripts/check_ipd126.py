import csv,json
from collections import defaultdict
from pathlib import Path
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-121-phase-prediction/blocks.csv');q=Path('results/IPD-124-core-response/blocks.csv')
out=Path('results/IPD-126-delay');out.mkdir(exist_ok=False)
keys=('network','index','mode','repeat','leaf','parent','seed')
phase={tuple(x[k] for k in keys):float(x['prefix_phase']) for x in csv.DictReader(q.open())}
g=defaultdict(list)
for x in csv.DictReader(p.open()):
 k=tuple(x[f] for f in keys);z=complex(float(x['cos']),float(x['sin']));v=z*np.exp(-.5j*phase[k])
 bound=2*np.sin(abs(phase[k])/4)
 assert abs(v.real-z.real)<=bound+1e-12
 g[k].append((z.real,v.real))
rows=[]
for k,v in g.items():
 a,b=np.array(v).T
 assert len(a)==66
 occ=lambda x:float(np.mean(x<=-.7)-np.mean(x>=.7))
 rows.append(dict(zip(keys,k))|dict(core_phase=phase[k],delay_us=phase[k]/(2*np.pi*1164)*1e6,bound=2*np.sin(abs(phase[k])/4),before=occ(a),after=occ(b),cos_before=float(a.mean()),cos_after=float(b.mean())))
assert len(rows)==2520
with (out/'metrics.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps({str(x):digest(x) for x in (p,q)},indent=2)+'\n')
for i in ('5','20','95'):
 for rep in ('1','3'):
  v=defaultdict(list)
  for x in rows:
   if x['index']==i and x['repeat']==rep:v[x['network'],x['mode']].append([x[k] for k in ('before','after','cos_before','cos_after','delay_us','bound')])
  m=np.array([np.median(v[f'R{n}','measured'],axis=0) for n in range(1,21)])
  s=np.array([np.median(v[f'R{n}','raw'],axis=0) for n in range(1,21)])
  print(i,rep,'measured',np.round(np.median(m,axis=0),3),'nominal',np.round(np.median(s,axis=0),3),'gap',np.round(np.median(m-s,axis=0),3),'positive after',sum(m[:,1]>s[:,1]))
