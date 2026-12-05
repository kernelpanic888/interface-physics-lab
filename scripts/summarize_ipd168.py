import csv,json,hashlib
from pathlib import Path
import numpy as np
def read(p):return list(csv.DictReader(p.open()))
p=Path('results/IPD-168-refined-strong');q=Path('results/IPD-167-robustness')
r=read(p/'phase.csv');d=read(p/'metrics.csv');s=read(p/'status.csv')
assert len(s)==36 and all(x['status']=='0' and x['completed']=='1' for x in s)
assert len(r)==36 and len(d)==18
m=json.loads((p/'outputs.json').read_text());assert len(m)==72
for k,v in m.items():
 f=Path(k);assert hashlib.sha256(f.read_bytes()).hexdigest()==v,k
 if f.suffix=='.bin':assert f.stat().st_size==6720000
 else:
  z=np.loadtxt(f);assert z.shape==(75,85) and np.array_equal(z[:,0],np.arange(21,96))
rows=[]
for x in read(q/'comparison.csv'):
 net=x['network'];mode=x['mode'];x={k:float(v) if k not in ('network','mode') else v for k,v in x.items()}
 x['D95']=float(next(z['D'] for z in d if z['network']==net and z['model']==mode))
 a=[z for z in r if z['network']==net and z['model']==mode];assert len(a)==2
 for key in ('half_margin','leaf_half','core_order','leaf_core'):
  x[f'{key}95']=float(np.mean([float(z[key]) for z in a]))
 x['Ddip']=int(x['D20']<min(x['D5'],x['D95']));x['reversal']=int(x['half_margin20']<0<x['half_margin95']);x['joint_full']=x['Ddip']*x['reversal'];rows.append(x)
with (p/'comparison.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for mode in ('same64','new64'):
 a=[x for x in rows if x['mode']==mode];assert len(a)==9
 print(mode,{k:float(np.mean([x[k] for x in a])) for k in a[0] if k not in ('network','mode')})
 print('counts',{k:sum(x[k] for x in a) for k in ('Ddip','reversal','joint_full')})
print('verified',len(m),'hashes')
