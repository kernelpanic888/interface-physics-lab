import csv,json,hashlib
from pathlib import Path
import numpy as np
p=Path('results/IPD-153-heterogeneous')
def rows(p):return list(csv.DictReader(p.open()))
r=rows(p/'phase.csv');d=rows(p/'metrics.csv');s=rows(p/'status.csv')
assert len(s)==20 and all(x['status']=='0' and x['completed']=='21' for x in s)
assert len(r)==420 and len(d)==20
m=json.loads((p/'outputs.json').read_text());assert len(m)==440
for k,v in m.items():
 f=Path(k);assert hashlib.sha256(f.read_bytes()).hexdigest()==v,k
 if f.suffix=='.bin':assert f.stat().st_size==6720000,k
cs=rows(p/'cycle-status.csv');c=rows(p/'cycle-summary.csv');prior=rows(Path('results/IPD-151-cycle-history/summary.csv'))
print('verified',len(m),'raw hashes','cycle records',len(cs),'empty',sum(int(x['count'])==0 for x in cs))
assert len(c)==600
nets={f'R{n}' for n in range(12,21)}
for mode,a in [('measured',c),('ascending',prior),('constant',prior),('calibrated',c)]:
 z=[x for x in a if x['network'] in nets and x['mode']==mode and x['order']=='4' and x['alpha']=='1']
 assert len(z)==18
 print(mode,'H/direct medians',*[np.median([float(x[k]) for x in z]) for k in ('H','direct')],'negative',*[sum(float(x[k])<0 for x in z) for k in ('H','direct')])
 print('MSE improvement',np.median([1-float(x['mse_full'])/float(x['mse_base']) for x in z]))
for net in ['R11']+sorted(nets):
 dd={i:float(next(x['D'] for x in d if x['network']==net and x['index']==str(i))) for i in (5,20)}
 vv={i:np.mean([float(x['half_margin']) for x in r if x['network']==net and x['index']==str(i)]) for i in (5,20)}
 print(net,dd,vv)
for mode in ('measured','calibrated'):
 for order in (1,2,4,8,16):
  for alpha in (.01,1,100):
   a=[x for x in c if x['network'] in nets and x['mode']==mode and x['order']==str(order) and float(x['alpha'])==alpha]
   print(mode,order,alpha,'negative H/direct',*[sum(float(x[k])<0 for x in a) for k in ('H','direct')],'median',*[np.median([float(x[k]) for x in a]) for k in ('H','direct')])
