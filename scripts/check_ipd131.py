import csv,gzip,json
from pathlib import Path
from collections import defaultdict
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-129-cycle-response/blocks.csv.gz');out=Path('results/IPD-131-alternating-transfer');out.mkdir(exist_ok=False)
keys=('network','index','mode','repeat')
record=('leaf','parent','seed')
fields=tuple(f'{k}{j}' for k in ('a','b') for j in range(4))+('target','parent_next')
g=defaultdict(lambda:defaultdict(list))
with gzip.open(p,'rt') as f:
 for x in csv.DictReader(f):
  g[tuple(x[k] for k in keys)][tuple(x[k] for k in record)].append([int(x['cycle']),*[float(x[k]) for k in fields]])
g={k:{r:np.array(v) for r,v in z.items()} for k,z in g.items()}
def fit(a):
 x,y=a[:,1:9],a[:,9];m=x.mean(0);s=np.maximum(x.std(0),1e-12);x=(x-m)/s
 beta=np.linalg.solve(x.T@x+np.eye(8),x.T@(y-y.mean()))/s
 return beta,y.mean()-m@beta
t=np.arange(12)-5.5
par=(-1.)**np.arange(12);par-=t*(par@t)/(t@t);par/=np.linalg.norm(par)
def score(a):
 n=len(a)//12;v=a[:n*12].reshape(n,12);v=v-v.mean(1,keepdims=True);v-=np.outer(v@t/(t@t),t)
 return v@par/np.maximum(np.linalg.norm(v,axis=1),1e-12)
def dot(a,b):return float(a@b/max(np.linalg.norm(a)*np.linalg.norm(b),1e-12))
def occ(a,b):
 x,y=score(a),score(b);ok=(abs(x)>=.5)&(abs(y)>=.5)
 return float(np.mean(ok&(x*y<0))-np.mean(ok&(x*y>0))) if len(x) else None
res=[]; direct=[]
for key,recs in g.items():
 net,i,mode,rep=key
 train=np.concatenate(list(recs.values()))
 beta,intercept=fit(train)
 comp=np.zeros((4,4));comp[0]=beta[:4];comp[1:,:-1]=np.eye(3)
 rho=float(max(abs(np.linalg.eigvals(comp))))
 signs=(-1.)**np.arange(1,5)
 num=float(beta[4:]@signs);den=float(1-beta[:4]@signs)
 opp=g[net,i,mode,'3' if rep=='1' else '1']
 av=[];bv=[]
 for r,v in opp.items():
  for z in np.split(v,np.where(np.diff(v[:,0])!=1)[0]+1):
   n=len(z)//12
   if not n:continue
   a=z[:n*12,9].reshape(n,12)@par
   b=z[:n*12,10].reshape(n,12)@par
   ok=abs(b)>1e-8
   av.extend(a[ok]);bv.extend(b[ok])
   direct.append(dict(zip(keys+record,key+r))|dict(n=int(ok.sum()),cross=float(a[ok]@b[ok]),parent_energy=float(b[ok]@b[ok])))
 a,b=np.array(av),np.array(bv)
 res.append(dict(zip(keys,key))|dict(**{f'a{j}':beta[j] for j in range(4)},**{f'b{j}':beta[4+j] for j in range(4)},intercept=intercept,rho=rho,num=num,den=den,H=num/den if abs(den)>1e-12 else None,n=len(a),median_direct=float(np.median(a/b)) if len(a) else None,pooled_direct=float(a@b/(b@b)) if len(a) else None))
for name,rows in [('summary',res),('direct',direct)]:
 with (out/f'{name}.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps({str(p):digest(p)},indent=2)+'\n')
assert len(res)==240
for i in ('5','20','95'):
 for mode in ('measured','raw'):
  for rep in ('1','3'):
   z=[x for x in res if x['index']==i and x['mode']==mode and x['repeat']==rep]
   print(i,mode,rep,'stable',sum(x['rho']<1 for x in z),'med',*[round(np.median([x[k] for x in z]),4) for k in ('num','den','H','median_direct','pooled_direct')],'neg',*[sum(x[k]<0 for x in z) for k in ('num','den','H','pooled_direct')])
