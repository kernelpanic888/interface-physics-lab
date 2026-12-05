import csv,gzip,json
from pathlib import Path
from collections import defaultdict
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from src.inspect_data import digest
p=Path('results/IPD-129-cycle-response/blocks.csv.gz');out=Path('results/IPD-132-order-ridge');out.mkdir(exist_ok=False)
keys=('network','index','mode','repeat');record=('leaf','parent','seed')
g=defaultdict(lambda:defaultdict(list))
with gzip.open(p,'rt') as f:
 for x in csv.DictReader(f):
  g[tuple(x[k] for k in keys)][tuple(x[k] for k in record)].append([float(x[k]) for k in ('cycle','a0','b0','target','parent_next')])
t=np.arange(12)-5.5;par=(-1.)**np.arange(12);par-=t*(par@t)/(t@t);par/=np.linalg.norm(par)
mats={};direct={}
for k,recs in g.items():
 rows=[];cross=energy=0.
 for v in recs.values():
  v=np.array(v)
  for z in np.split(v,np.where(np.diff(v[:,0])!=1)[0]+1):
   if len(z)<16:continue
   a=sliding_window_view(z[:,1],16)[:,::-1];b=sliding_window_view(z[:,2],16)[:,::-1]
   rows.append(np.column_stack([a,b,z[15:,3:5]]))
   y=z[15:,3];pn=z[15:,4];n=len(y)//12
   a=y[:n*12].reshape(n,12)@par;b=pn[:n*12].reshape(n,12)@par
   ok=abs(b)>1e-8;cross+=a[ok]@b[ok];energy+=b[ok]@b[ok]
 mats[k]=np.concatenate(rows);direct[k]=cross/energy
del g
def fit(a,b,idx,alpha):
 x,y=a[:,idx],a[:,-2];m=x.mean(0);s=np.maximum(x.std(0),1e-12);x=(x-m)/s
 beta=np.linalg.solve(x.T@x+alpha*np.eye(len(idx)),x.T@(y-y.mean()))/s
 return beta,(b[:,idx]-m)@beta+y.mean()
res=[]
for k,b in mats.items():
 net,i,mode,rep=k;a=mats[net,i,mode,'3' if rep=='1' else '1']
 y=b[:,-2]
 for order in (1,2,4,8,16):
  signs=(-1.)**np.arange(1,order+1)
  for alpha in (.01,1,100):
   ba,base=fit(a,b,np.arange(order),alpha)
   beta,full=fit(a,b,np.r_[np.arange(order),16+np.arange(order)],alpha)
   num=float(beta[order:]@signs);den=float(1-beta[:order]@signs)
   comp=np.zeros((order,order));comp[0]=beta[:order];comp[1:,:-1]=np.eye(order-1)
   rho=float(max(abs(np.linalg.eigvals(comp))))
   res.append(dict(zip(keys,k))|dict(order=order,alpha=alpha,n=len(y),N=num,D=den,H=num/den if abs(den)>1e-12 else None,rho=rho,direct=direct[k],mse_base=float(np.mean((y-base)**2)),mse_full=float(np.mean((y-full)**2))))
assert len(res)==3600
with (out/'summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=res[0]);w.writeheader();w.writerows(res)
(out/'inputs.json').write_text(json.dumps({str(p):digest(p)},indent=2)+'\n')
for mode in ('measured','raw'):
 for order in (1,2,4,8,16):
  for alpha in (.01,1,100):
   z=[x for x in res if x['index']=='20' and x['mode']==mode and x['order']==order and x['alpha']==alpha]
   print(mode,order,alpha,'neg N/H/direct',*[sum(x[k]<0 for x in z) for k in ('N','H','direct')],'stable',sum(x['rho']<1 for x in z),'median H',round(np.median([x['H'] for x in z]),4),'gain',round(np.median([1-x['mse_full']/x['mse_base'] for x in z]),4))
