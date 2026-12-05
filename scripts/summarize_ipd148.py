"""Audit exact-state continuation and three-anchor signature."""
import csv,json,hashlib
from pathlib import Path
import numpy as np
p=Path('results/IPD-148-strong-continuation')
def rows(p):return list(csv.DictReader(p.open()))
r=rows(p/'phase.csv');d=rows(p/'metrics.csv');s=rows(p/'status.csv')
assert len(s)==36 and all(x['status']=='0' and x['completed']=='75' for x in s)
assert len(r)==2700 and len(d)==18
m=json.loads((p/'outputs.json').read_text());assert len(m)==2736
for k,v in m.items():
 f=Path(k);assert hashlib.sha256(f.read_bytes()).hexdigest()==v,k
 if f.suffix=='.bin':assert f.stat().st_size==6720000,k
p147=Path('results/IPD-147-history-transfer')
p145=Path('results/IPD-145-shifted-gain')
base=rows(p147/'comparison.csv')
a=rows(p145/'phase.csv');b=rows(p145/'metrics.csv')
out=[]
for x in base:
 net=x['network'];mode=x['mode'];model='measured' if mode=='measured' else 'typical30'
 ph=r if mode=='ascending' else a;sc=d if mode=='ascending' else b
 step='0' if mode=='measured' else '32'
 z=[v for v in ph if v['network']==net and v['index']=='95' and v['model']==model and v['step']==step]
 assert len(z)==2
 q=[float(v['D']) for v in sc if v['network']==net and v['index']=='95' and v['model']==model and v.get('step','32')==step]
 assert len(q)==1
 x={k:float(v) if k not in ('network','mode') else v for k,v in x.items()}
 x['D95']=q[0]
 for key in ('half_margin','leaf_half','core_order','leaf_core'):
  v=[float(w[key]) for w in z];x[f'{key}95']=np.mean(v)
  if key=='half_margin':x[f'{key}95_repeat1'],x[f'{key}95_repeat3']=v
 x['Ddip']=int(x['D20']<min(x['D5'],x['D95']))
 x['reversal']=int(x['half_margin20']<0<x['half_margin95'])
 x['joint']=x['Ddip']*x['reversal'];out.append(x)
with (p/'comparison.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
for mode in ('measured','independent','ascending'):
 z=[x for x in out if x['mode']==mode]
 print(mode,{key:float(np.mean([x[key] for x in z])) for key in z[0] if key not in ('network','mode')})
 print('counts',{key:sum(x[key] for x in z) for key in ('Ddip','reversal','joint')})
print('verified',len(m),'hashes')
