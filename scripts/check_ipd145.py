import csv,json,subprocess,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.signal import hilbert
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest
from src.evaluate import load
from src.local_geometry import local_candidates
from src.topology import decode_topology,unique
out=Path('results/IPD-145-shifted-gain');out.mkdir(exist_ok=False)
raw=Path('data/raw/ipd145');raw.mkdir(exist_ok=False)
exe=raw/'circuit';subprocess.run(['c++','-O3','-std=c++17','scripts/circuit_ipd142.cpp','-o',str(exe)],check=True)
inputs={};outputs={};status=[];phase=[];ranksrows=[]
def track(p):inputs[str(p)]=digest(p);return p
selection=track(Path('results/IPD-140-coupling-scale/selection.json'));assert digest(selection)=='ff6ebd13d53eac20edf391d025f185a58498afbbb9cac87cc7c540edf2fcabb4'
tab=track(Path('results/IPD-138-smooth-diode/typical.bin'))
models=[('typical30',.30,1130,tab)]
def measure(v,truth):
 spec=np.fft.rfft(v,axis=0);power=np.sum(abs(spec)**2,axis=1);peak=900+np.argmax(power[900:1401]);low=450+np.argmax(power[450:701])
 _,cand=local_candidates(truth);matches=[(e,a,1/len(ps)) for e,ps in cand.items() for a in ps]
 edges,alt=(tuple(np.array([m[j] for m in matches]).T) for j in (0,1))
 weights=np.array([m[2] for m in matches]);weights/=weights.sum()
 leaf=np.flatnonzero(truth.sum(1)==1);parent=np.argmax(truth[leaf],axis=1)
 def pm(center,width):
  b=np.fft.irfft(spec*(abs(np.arange(len(spec))-center)<=width)[:,None],n=30000,axis=0)
  p=np.exp(1j*np.angle(hilbert(b,axis=0)[3000:-3000]));q=(p.conj().T@p/len(p)).real
  return float(weights@(q[edges]-q[alt])),float(np.mean(q[leaf,parent])),float(np.mean(abs(p.mean(1))))
 h,c=pm(peak/2,10),pm(peak,20)
 return dict(peak=int(peak),low=int(low),half_margin=h[0],leaf_half=h[1],half_order=h[2],core_margin=c[0],leaf_core=c[1],core_order=c[2])
def run(job):
 net,i,rep,m,scale,ref,table,step,graph,init,clock=job
 path=raw/f'{net}-{i}-{rep}-{m}-{step}.bin'
 code=subprocess.run([str(exe),str(graph),str(init),str(path),str(step),str(clock),str(i/100*scale),str(table)]).returncode
 sha=digest(path);v=np.fromfile(path,dtype=np.float64)
 ok=code==0 and len(v)==30000*28 and np.isfinite(v).all()
 return dict(network=net,index=i,repeat=rep,model=m,step=step,scale=scale,status=0 if ok else code or -1,samples=len(v)//28),str(path),sha,v.reshape(30000,28) if ok else None
def write(path,r):
 with path.open('w') as f:
  w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
# frozen nearest indices from IPD-144, before reading D.
nearest=track(Path('results/IPD-144-joint-state/summary.csv'))
selected={(x['network'],x['model']):int(x['nearest_core_index']) for x in csv.DictReader(nearest.open()) if x['repeat']=='mean' and x['core_tol']=='0.025' and x['half_tol']=='0.05'}
assert selected=={('R1','nominal'):7,('R1','fixed'):9,('R1','typical'):12,('R11','nominal'):9,('R11','fixed'):12,('R11','typical'):12}
shift_rows=[]
for (net,m),i in selected.items():
 truth=np.loadtxt(track(Path('results/IPD-142-full-feedback')/f'{net}-adjacency.txt'))
 v=[np.fromfile(track(Path('data/raw/ipd143')/f'{net}-{m}-{rep}-{i}.bin'),dtype=np.float64).reshape(30000,28) for rep in (1,3)]
 q,mse=fit_scores(*temporal_design(*v),[.01],gram=True);rank=ranks(q[0],truth)
 np.savez_compressed(out/f'shift-{net}-{m}-{i}.npz',scores=q,mse=mse,ranks=rank)
 shift_rows.append(dict(network=net,model=m,index=i,D=float(rank.mean())))
write(out/'shifted-D.csv',shift_rows)
print('shifted D',shift_rows,flush=True)
with ThreadPoolExecutor(max_workers=6) as pool:
 for n in range(1,21):
  net=f'R{n}';truth,_=decode_topology(np.loadtxt(track(unique(Path('data/raw/ipd09/structure'),f'Net_{n}.dat'))))
  graph=out/f'{net}-adjacency.txt';np.savetxt(graph,truth,fmt='%d')
  z=load(track(unique(Path('data/raw/ipd111')/net if n<=10 else Path('data/raw/ipd69')/net,'ST_0_1.dat')))
  pk=900+np.argmax(abs(np.fft.rfft(z-z.mean(0),axis=0))[900:1401],axis=0)
  clocks={}
  for ref in (1113,1130):
   path=out/f'{net}-{ref}-clock.txt';np.savetxt(path,pk/ref,fmt='%.17g');clocks[ref]=path
  jobs=[]
  for i in (5,20,95):
   for rep in (1,3):
    rng=np.random.default_rng(np.random.SeedSequence([142,n,i,rep]));ini=rng.uniform(-1,1,size=(28,3));ini[:,2]=rng.uniform(0,.1,size=28)
    path=out/f'{net}-{i}-{rep}-initial.txt';np.savetxt(path,ini,fmt='%.17g')
    for m,scale,ref,table in models:
     for step in ((32,64) if n in (1,11) else (32,)):
      jobs.append((net,i,rep,m,scale,ref,table,step,graph,path,clocks[ref]))
  data={}
  for s,path,sha,v in pool.map(run,jobs):
   status.append(s);outputs[path]=sha
   if v is not None:
    k=(s['index'],s['model'],s['step'],s['repeat']);data[k]=v
    phase.append(dict(**{x:s[x] for x in ('network','index','repeat','model','step')},**measure(v,truth)))
  for i in (5,20,95):
   for rep in (1,3):
    root=Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')
    v=load(track(unique(root/net,f'ST_{i}_{rep}.dat')))
    data[i,'measured',0,rep]=v;phase.append(dict(network=net,index=i,repeat=rep,model='measured',step=0,**measure(v,truth)))
   for m,step in [('measured',0)]+[(m,step) for m,*_ in models for step in ((32,64) if n in (1,11) else (32,))]:
    if not all((i,m,step,rep) in data for rep in (1,3)):continue
    q,mse=fit_scores(*temporal_design(data[i,m,step,1],data[i,m,step,3]),[.01],gram=True)
    rank=ranks(q[0],truth);np.savez_compressed(out/f'{net}-{i}-{m}-{step}.npz',scores=q,mse=mse,ranks=rank)
    ranksrows.append(dict(network=net,index=i,model=m,step=step,D=float(rank.mean())))
  write(out/'status.csv',status);write(out/'phase.csv',phase);write(out/'metrics.csv',ranksrows)
  (out/'outputs.partial.json').write_text(json.dumps(outputs,indent=2)+'\n')
  print(net,len(status),flush=True)
assert len(status)==132
for p in (Path('scripts/circuit_ipd142.cpp'),Path('results/IPD-138-smooth-diode/curve.json')):track(p)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
(out/'outputs.json').write_text(json.dumps(outputs,indent=2)+'\n')
