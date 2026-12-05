import csv,json,hashlib
from pathlib import Path
import numpy as np
def read(p):return list(csv.DictReader(p.open()))
p=Path('results/IPD-156-homogeneous-strong');q=Path('results/IPD-155-parameter-controls')
r=read(p/'phase.csv')+[x for x in read(q/'phase.csv') if x['model']=='homogeneous'];d=read(p/'metrics.csv')+[x for x in read(q/'metrics.csv') if x['model']=='homogeneous']
s=read(p/'status.csv');assert len(s)==18 and all(x['status']=='0' and x['completed']=='75' for x in s)
assert len(r)==1728 and len(d)==27
h=json.loads((p/'outputs.json').read_text());assert len(h)==1368
for k,v in h.items():
 f=Path(k);assert hashlib.sha256(f.read_bytes()).hexdigest()==v,k
 if f.suffix=='.bin':assert f.stat().st_size==6720000,k
prior=read(Path('results/IPD-154-heterogeneous-strong/comparison.csv'))
out=[]
for n in range(12,21):
 net=f'R{n}'
 for mode in ('measured','ascending','calibrated','homogeneous'):
  if mode!='homogeneous':
   if n==11:continue
   x=next(x for x in prior if x['network']==net and x['mode']==mode)
   a={k:float(v) if k not in ('network','mode') else v for k,v in x.items() if k in ('network','mode') or k.startswith(('D','half_margin','leaf_half','core_order','leaf_core')) and 'repeat' not in k}
  else:
   a=dict(network=net,mode=mode)
   for i in (5,20,95):
    a[f'D{i}']=float(next(x['D'] for x in d if x['network']==net and x['index']==str(i)))
    for key in ('half_margin','leaf_half','core_order','leaf_core'):
     a[f'{key}{i}']=float(np.mean([float(x[key]) for x in r if x['network']==net and x['index']==str(i)]))
  a['Ddip']=int(a['D20']<min(a['D5'],a['D95']));a['reversal']=int(a['half_margin20']<0<a['half_margin95']);a['joint']=a['Ddip']*a['reversal'];out.append(a)
with (p/'comparison.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
for mode in ('measured','ascending','calibrated','homogeneous'):
 a=[x for x in out if x['network']!='R11' and x['mode']==mode];assert len(a)==9
 print(mode, {k:round(float(np.mean([x[k] for x in a])),6) for k in a[0] if k not in ('network','mode')})
 print('counts',{k:sum(x[k] for x in a) for k in ('Ddip','reversal','joint')})
print('verified',len(h),'hashes')
