import csv,json
from pathlib import Path
import numpy as np
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path('results/IPD-136-coupler-audit');out.mkdir(exist_ok=False)
inputs={};nodes=[];edges=[];div=[]
def track(p):inputs[str(p)]=digest(p);return p
for n in range(1,21):
 net=f'R{n}';truth,_=decode_topology(np.loadtxt(track(unique(Path('data/raw/ipd09/structure'),f'Net_{n}.dat'))))
 degree=truth.sum(1)
 for i in (5,20,95):
  for rep in (1,3):
   root=Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')
   v=load(track(unique(root/net,f'ST_{i}_{rep}.dat')))[6000:27000]
   s=v@truth.T-v*degree
   for j in range(28):
    a=abs(s[:,j]);nodes.append(dict(network=net,index=i,repeat=rep,node=j,degree=int(degree[j]),peak=float(a.max()),**{f'over{rail}_{name}':float(np.mean(a*gain>rail)) for rail in (5,9) for name,gain in (('pre',1),('post',i/100))}))
   for a,b in zip(*np.where(np.triu(truth,1))):
    x=abs(v[:,a]-v[:,b]);edges.append(dict(network=net,index=i,repeat=rep,a=int(a),b=int(b),leaf=int(degree[a]==1 or degree[b]==1),peak=float(x.max()),**{f'over{rail}_{name}':float(np.mean(x*gain>rail)) for rail in (5,9) for name,gain in (('pre',1),('post',i/100))}))
for index in range(101):
 t=min(index,99)/99
 for rt in (8000,10000,12000):
  for rw in (40,100):
   gain=t*500000/(500000+rw+rt*t*(1-t))
   div.append(dict(index=index,tap=t,rt=rt,rw=rw,gain=gain,error=gain-index/100))
assert len(nodes)==3360 and len(div)==606
for name,rows in [('nodes',nodes),('edges',edges),('divider',div)]:
 with (out/f'{name}.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for p in (Path('evidence/sources/X9C103/datasheet.pdf'),Path('evidence/sources/PMC6961064.html'),Path('evidence/sources/PMC6961064-figures/fig4.jpg'),Path('evidence/sources/PMC6961064-figures/fig5.jpg')):track(p)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
print('max divider error',max(abs(x['error']) for x in div))
for i in (5,20,95):
 print('divider',i,min(x['gain'] for x in div if x['index']==i),max(x['gain'] for x in div if x['index']==i))
 for name,r in [('all nodes',nodes),('leaves',[x for x in nodes if x['degree']==1]),('all edges',edges),('leaf edges',[x for x in edges if x['leaf']])]:
  z=[x for x in r if x['index']==i]
  print(i,name,len(z),*[round(np.mean([x[k] for x in z]),6) for k in ('over5_pre','over9_pre','over5_post','over9_post')], 'maxpeak',round(max(x['peak'] for x in z),3))
