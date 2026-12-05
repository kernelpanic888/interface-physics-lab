"""Exact maxcut and local spin-flip comparison for antipodal phase groups."""
import csv,json,io,zipfile
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from scipy.optimize import milp,Bounds,LinearConstraint
from src.inspect_data import digest
from src.evaluate import load
from src.topology import unique,decode_topology
out=Path('results/IPD-171-static-cut');out.mkdir(exist_ok=False)
inputs={};records=[];opt=[]
def track(p):inputs[str(p)]=digest(p);return p
def write(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def maxcut(A,net):
 e=np.array(np.where(np.triu(A,1))).T;n=len(e)
 G=np.zeros((2*n,28+n));rhs=np.r_[np.zeros(n),np.full(n,2.)]
 for j,(a,b) in enumerate(e):
  G[j,a]=G[j,b]=-1;G[j,28+j]=1
  G[n+j,a]=G[n+j,b]=1;G[n+j,28+j]=1
 ub=np.ones(28+n);ub[0]=0
 q=milp(np.r_[np.zeros(28),-np.ones(n)],integrality=np.r_[np.ones(28),np.zeros(n)],bounds=Bounds(np.zeros(28+n),ub),constraints=LinearConstraint(G,-np.inf,rhs),options={'time_limit':120.})
 best=None if q.x is None else int(round(-q.fun));bound=None if getattr(q,'mip_dual_bound',None) is None else float(-q.mip_dual_bound)
 row=dict(network=net,edges=n,best_cut=best,bound=bound,status=q.status,message=q.message,exact=int(q.status==0),mip_gap=getattr(q,'mip_gap',None));opt.append(row);write('maxcut.csv',opt)
 if q.x is not None:
  spin=np.where(q.x[:28]>=.5,1,-1)
  assert int(np.sum(spin[e[:,0]]!=spin[e[:,1]]))==best
  np.savetxt(out/f'{net}-maxcut-spins.txt',spin,fmt='%d')
 return best if q.status==0 else None
graphs={f'R{n}':np.loadtxt(track(Path('results/IPD-142-full-feedback')/f'R{n}-adjacency.txt')).astype(int) for n in range(1,21)}
graphs['ER']=decode_topology(np.loadtxt(track(Path('data/raw/ipd160/Adj_ER.dat'))))[0]
graphs['SW']=decode_topology(np.loadtxt(track(Path('data/raw/ipd160/Adj_SW.dat'))))[0]
best={net:maxcut(A,net) for net,A in graphs.items() if net!='ER'};assert np.array_equal(graphs['ER'],graphs['R1']);best['ER']=best['R1']
def group(v):
 N=len(v);trim=N//10;spec=np.fft.rfft(v-v.mean(0),axis=0);p=np.median(abs(spec)**2,axis=1);peak=10+int(np.argmax(p[10:N//4+1]));f=np.arange(len(spec))
 def phase(center,width):
  b=np.fft.irfft(spec*(abs(f-center)<=width)[:,None],n=N,axis=0)
  return np.exp(1j*np.angle(hilbert(b,axis=0)[trim:-trim:30]))
 h=phase(peak/2,max(1,peak/2*10/582));c=phase(peak,max(1,peak*20/1164))
 axis=(h*h).mean(1);ok=(abs(c.mean(1))>=.75)&(abs(h.mean(1))<=.35)&(abs(axis)>=.75)
 spin=np.where((h*np.exp(-.5j*np.angle(axis))[:,None]).real>=0,1,-1)
 return spin[ok],len(spin)
def analyze(v,domain,net,i,rep):
 ss,n=group(v);A=graphs[net];e=np.array(np.where(np.triu(A,1))).T;degree=A.sum(0);labels=np.arange(28)
 key=dict(domain=domain,network=net,index=i,repeat=rep,n_samples=n,n_valid=len(ss))
 for mode in ['observed']+[str(s) for s in range(17101,17109)]:
  perm=labels.copy()
  if mode!='observed':
   rng=np.random.default_rng(int(mode))
   for k in np.unique(degree):
    idx=np.flatnonzero(degree==k);perm[idx]=rng.permutation(idx)
  spin=ss[:,perm]
  if len(spin):
   cut=np.sum(spin[:,e[:,0]]!=spin[:,e[:,1]],axis=1)
   improve=spin*(spin@A)>0
   row=dict(**key,mode=mode,cut_fraction=float(np.mean(cut)/len(e)),regret=float(np.mean(best[net]-cut)/len(e)) if best[net] is not None else None,improving_vertex_fraction=float(improve.mean()),locally_optimal_fraction=float(np.mean(~improve.any(1))),optimal_fraction=float(np.mean(cut==best[net])) if best[net] is not None else None,status='ok')
  else:row=dict(**key,mode=mode,cut_fraction=None,regret=None,improving_vertex_fraction=None,locally_optimal_fraction=None,optimal_fraction=None,status='no valid phase samples')
  records.append(row)
for n in range(1,21):
 net=f'R{n}'
 for i in (5,20,95):
  for rep in (1,3):
   f=track(unique(Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')/net,f'ST_{i}_{rep}.dat'));analyze(load(f),'measured',net,i,rep)
 print('measured',net,flush=True)
for n in range(12,21):
 net=f'R{n}'
 for i in (5,20,95):
  for rep in (1,3):
   for domain,folder,model in [('original','ipd147' if i<95 else 'ipd148','typical30'),('homogeneous','ipd155' if i<95 else 'ipd156','homogeneous')]+([('constant','ipd157','constant')] if i==20 else []):
    p=track(Path('data/raw')/folder/f'{net}-{model}-{rep}-{i}.bin');analyze(np.fromfile(p,dtype=np.float64).reshape(30000,28),domain,net,i,rep)
for net,indices in [('ER',(1,2,15)),('SW',(3,19))]:
 with zipfile.ZipFile(track(Path('data/raw/ipd160')/f'TS_{net}.zip')) as z:
  for i in indices:analyze(np.loadtxt(io.BytesIO(z.read(f'ST_{i}.dat'))),'analog',net,i,0)
assert len(records)==251*9
write('metrics.csv',records);(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
