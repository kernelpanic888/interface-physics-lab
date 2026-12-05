"""Matched seed/time comparison of constant gain and ascending history."""
import csv,json,hashlib
from pathlib import Path
import numpy as np
p=Path('results/IPD-149-matched-control')
def rows(p):return list(csv.DictReader(p.open()))
r=rows(p/'phase.csv');d=rows(p/'metrics.csv');s=rows(p/'status.csv')
assert len(s)==36 and all(x['status']=='0' and x['completed']=='21' for x in s)
assert len(r)==756 and len(d)==36
m=json.loads((p/'outputs.json').read_text());assert len(m)==792
for k,v in m.items():
 f=Path(k);assert hashlib.sha256(f.read_bytes()).hexdigest()==v,k
 if f.suffix=='.bin':assert f.stat().st_size==6720000,k
q=Path('results/IPD-147-history-transfer')
a=rows(q/'phase.csv');b=rows(q/'metrics.csv')
data=[]
for n in sorted(set(x['network'] for x in r)):
 for rep in ('1','3'):
  def one(z,i):
   return next(x for x in z if x['network']==n and x['repeat']==rep and x['index']==str(i))
  x={'network':n,'repeat':rep}
  for key in ('half_margin','leaf_half','core_order','leaf_core'):
   for mode,row in [('constant_first',one(r,0)),('constant_last',one(r,20)),('ascending_last',one(a,20))]:
    x[mode+'_'+key]=float(row[key])
   x['delta_'+key]=x['ascending_last_'+key]-x['constant_last_'+key]
  data.append(x)
with (p/'paired-phase.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
for key in data[0]:
 if key in ('network','repeat'):continue
 v=np.array([x[key] for x in data]);g=np.array([np.mean([x[key] for x in data if x['network']==n]) for n in sorted(set(x['network'] for x in data))])
 print(key,'mean',v.mean(),'negative reps',sum(v<0),'negative graphs',sum(g<0))
D=[]
for n in sorted(set(x['network'] for x in d)):
 def one(z,i):return float(next(x['D'] for x in z if x['network']==n and x['index']==str(i)))
 D.append(dict(network=n,constant_first=one(d,0),constant_last=one(d,20),ascending_last=one(b,20)))
with (p/'paired-D.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=D[0]);w.writeheader();w.writerows(D)
print('D means',{k:np.mean([x[k] for x in D]) for k in D[0] if k!='network'},'ascending lower',sum(x['ascending_last']<x['constant_last'] for x in D))
print('verified',len(m),'hashes')
