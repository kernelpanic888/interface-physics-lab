import csv,json,hashlib
from pathlib import Path
import numpy as np
p=Path('results/IPD-167-robustness')
def read(p):return list(csv.DictReader(p.open()))
r=read(p/'phase.csv');d=read(p/'metrics.csv');s=read(p/'status.csv')
assert len(r)==72 and len(d)==36 and len(s)==36 and all(x['status']=='0' and x['completed']=='2' for x in s)
m=json.loads((p/'outputs.json').read_text());assert len(m)==108
for k,v in m.items():
 f=Path(k);assert hashlib.sha256(f.read_bytes()).hexdigest()==v,k
 if f.suffix=='.bin':assert f.stat().st_size==6720000
 else:assert np.loadtxt(f).shape==(21,85)
c=read(p/'cycle-summary.csv');cs=read(p/'cycle-status.csv')
assert len(c)==810
print('verified',len(m),'cycle records',len(cs),'empty',sum(int(x['count'])==0 for x in cs))
rows=[]
for mode in ('same64','new64'):
 for n in range(12,21):
  net=f'R{n}';x=dict(network=net,mode=mode)
  for i in (5,20):
   x[f'D{i}']=float(next(z['D'] for z in d if z['network']==net and z['model']==mode and z['index']==str(i)))
   a=[z for z in r if z['network']==net and z['model']==mode and z['index']==str(i)];assert len(a)==2
   for key in ('half_margin','leaf_half','core_order','leaf_core'):
    x[f'{key}{i}']=float(np.mean([float(z[key]) for z in a]))
  x['joint']=int(x['D20']<x['D5'] and x['half_margin20']<0);rows.append(x)
with (p/'comparison.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for mode in ('same64','new64'):
 a=[x for x in rows if x['mode']==mode]
 print(mode,{k:float(np.mean([x[k] for x in a])) for k in a[0] if k not in ('network','mode')},'joint count',sum(x['joint'] for x in a))
 z=[x for x in c if x['mode']==mode and x['order']=='4' and x['alpha']=='1'];assert len(z)==18
 print('H/direct',*[np.median([float(x[k]) for x in z]) for k in ('H','direct')])
