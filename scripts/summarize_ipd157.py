import csv,json,hashlib
from pathlib import Path
import numpy as np
def read(p): return list(csv.DictReader(p.open()))
p=Path('results/IPD-157-history-clock')
r=read(p/'phase.csv');d=read(p/'metrics.csv');s=read(p/'status.csv')
assert len(s)==36 and all(x['status']=='0' and x['completed']=='21' for x in s)
assert len(r)==756 and len(d)==36
m=json.loads((p/'outputs.json').read_text());assert len(m)==792
for k,v in m.items():
 f=Path(k);assert hashlib.sha256(f.read_bytes()).hexdigest()==v,k
 if f.suffix=='.bin':assert f.stat().st_size==6720000,k
c=read(p/'cycle-summary.csv');cs=read(p/'cycle-status.csv');assert len(c)==810
print('verified',len(m),'cycle records',len(cs),'empty',sum(int(x['count'])==0 for x in cs))
q=Path('results/IPD-155-parameter-controls')
old=Path('results/IPD-147-history-transfer')
data=[]
for n in range(12,21):
 net=f'R{n}'
 for mode,folder,model,i0 in [('constant',p,'constant',0),('oldclock',p,'oldclock',5),('homogeneous',q,'homogeneous',5),('original',old,'typical30',5)]:
  a=read(folder/'phase.csv');b=read(folder/'metrics.csv')
  x=dict(network=net,mode=mode,first=i0)
  for i in (i0,20):
   j='first' if i==i0 else 'middle'
   x[j+'_D']=float(next(z['D'] for z in b if z['network']==net and z['model']==model and z['index']==str(i)))
   for key in ('half_margin','leaf_half','core_order','leaf_core'):
    z=[float(v[key]) for v in a if v['network']==net and v['model']==model and v['index']==str(i)];assert len(z)==2
    x[j+'_'+key]=np.mean(z)
  data.append(x)
with (p/'comparison.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
for mode in ('constant','oldclock','homogeneous','original'):
 a=[x for x in data if x['mode']==mode]
 print(mode,{k:float(np.mean([x[k] for x in a])) for k in a[0] if k not in ('network','mode','first')})
 print('negative middle',sum(x['middle_half_margin']<0 for x in a),'middle below first',sum(x['middle_D']<x['first_D'] for x in a))
 for other in ('constant','oldclock','homogeneous','original'):
  if other==mode:continue
  b=[x for x in data if x['mode']==other]
  print('paired vs',other,'margin',sum(x['middle_half_margin']<y['middle_half_margin'] for x,y in zip(a,b)),'D',sum(x['middle_D']<y['middle_D'] for x,y in zip(a,b)))
for mode,xs in [('constant',c),('oldclock',c),('homogeneous',read(q/'cycle-summary.csv')),('original',read(Path('results/IPD-151-cycle-history/summary.csv'))),('measured',c)]:
 z=[x for x in xs if x['network'] in {f'R{n}' for n in range(12,21)} and x['mode']==('ascending' if mode=='original' else mode) and x['order']=='4' and x['alpha']=='1']
 assert len(z)==18
 print(mode,'H/direct',*[np.median([float(x[k]) for x in z]) for k in ('H','direct')],'negative',*[sum(float(x[k])<0 for x in z) for k in ('H','direct')])
