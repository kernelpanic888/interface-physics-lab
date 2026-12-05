"""Audit complete held-out ascending history run against frozen IPD-147 gate."""
import csv,json,hashlib
from pathlib import Path
import numpy as np
p=Path('results/IPD-147-history-transfer')
def rows(p):return list(csv.DictReader(p.open()))
r=rows(p/'phase.csv');d=rows(p/'metrics.csv');s=rows(p/'status.csv')
assert len(s)==36 and all(x['status']=='0' and x['completed']=='21' for x in s)
assert len(r)==756 and len(d)==36
m=json.loads((p/'outputs.json').read_text());assert len(m)==792
for k,v in m.items():
 f=Path(k);assert hashlib.sha256(f.read_bytes()).hexdigest()==v,k
 if f.suffix=='.bin':assert f.stat().st_size==6720000,k
prior=Path('results/IPD-145-shifted-gain')
a=rows(prior/'phase.csv');b=rows(prior/'metrics.csv')
def phase(rows,net,index,model,key):
 z=[float(x[key]) for x in rows if x['network']==net and x['index']==str(index) and x['model']==model and x['step']==('0' if model=='measured' else '32')]
 assert len(z)==2
 return np.mean(z),z
def score(rows,net,index,model):
 z=[float(x['D']) for x in rows if x['network']==net and x['index']==str(index) and x['model']==model and x.get('step','32')==('0' if model=='measured' else '32')]
 assert len(z)==1
 return z[0]
out=[]
for n in range(2,21):
 if n==11:continue
 net=f'R{n}'
 for mode,ph,sc,model in [('measured',a,b,'measured'),('independent',a,b,'typical30'),('ascending',r,d,'typical30')]:
  x={'network':net,'mode':mode}
  for i in (5,20):
   x[f'D{i}']=score(sc,net,i,model)
   for key in ('half_margin','leaf_half','core_order','leaf_core'):
    v,z=phase(ph,net,i,model,key);x[f'{key}{i}']=v
    if key=='half_margin': x[f'{key}{i}_repeat1'],x[f'{key}{i}_repeat3']=z
  out.append(x)
with (p/'comparison.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
for mode in ('measured','independent','ascending'):
 z=[x for x in out if x['mode']==mode];neg=sum(x['half_margin20']<0 for x in z);dip=sum(x['D20']<x['D5'] for x in z)
 print(mode,'negative',neg,'dip',dip,'both',sum(x['half_margin20']<0 and x['D20']<x['D5'] for x in z))
 print({key:float(np.mean([x[key] for x in z])) for key in z[0] if key not in ('network','mode')})
 print('continue to 95?',neg>9 and dip>9)
print('verified all',len(m),'raw hashes')
