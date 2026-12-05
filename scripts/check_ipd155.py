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
out=Path('results/IPD-155-parameter-controls');out.mkdir(exist_ok=False)
raw=Path('data/raw/ipd155');raw.mkdir(exist_ok=False)
exe=raw/'circuit';subprocess.run(['c++','-O3','-std=c++17','scripts/circuit_ipd153.cpp','-o',str(exe)],check=True)
inputs={};outputs={};status=[];phase=[];ranksrows=[]
def track(p):inputs[str(p)]=digest(p);return p
selection=track(Path('results/IPD-140-coupling-scale/selection.json'));assert digest(selection)=='ff6ebd13d53eac20edf391d025f185a58498afbbb9cac87cc7c540edf2fcabb4'
names=('typical','low_v','high_v');tabs=[track(Path('results/IPD-138-smooth-diode')/f'{x}.bin') for x in names]
models=[('homogeneous',.30,0,tabs),('permuted',.30,0,tabs)]
chosen=list(csv.DictReader(track(Path('results/IPD-152-zero-calibration/selection.csv')).open()))
states=list(csv.DictReader(track(Path('results/IPD-152-zero-calibration/states.csv')).open()))
target=np.mean([[float(x['lag1_train']),float(x['lag2_train'])] for x in chosen],axis=0)
hom=min(states,key=lambda q:np.linalg.norm(target-np.array([float(q['lag1']),float(q['lag2'])])))
(out/'homogeneous.json').write_text(json.dumps(dict(target=target.tolist(),candidate=hom),indent=2)+'\n')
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
 net,rep,m,scale,ref,table,graph,init,clock=job
 path=raw/f'{net}-{m}-{rep}'
 code=subprocess.run([str(exe),str(graph),str(init),str(path),'32',str(clock),str(scale),*map(str,table)]).returncode
 return job,code,path
def write(path,r):
 with path.open('w') as f:
  w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
jobs=[];truths={};prior=Path('results/IPD-142-full-feedback')
for net in tuple(f'R{n}' for n in range(12,21)):
 graph=track(prior/f'{net}-adjacency.txt');truths[net]=np.loadtxt(graph)
 rows=sorted([x for x in chosen if x['network']==net],key=lambda x:int(x['channel']));assert len(rows)==28
 perm=np.random.default_rng(np.random.SeedSequence([155,int(net[1:])])).permutation(28)
 np.savetxt(out/f'{net}-permutation.txt',perm,fmt='%d')
 for m,scale,ref,table in models:
  assigned=[hom]*28 if m=='homogeneous' else [rows[i] for i in perm]
  params=[[float(x['frequency_train'])/float(y['frequency'] if m=='homogeneous' else y['frequency_selected']),float(y['RC']),float(y['zrate']),names.index(y['diode'])] for x,y in zip(rows,assigned)]
  clock=out/f'{net}-{m}-params.txt';np.savetxt(clock,params,fmt=['%.17g','%.17g','%.17g','%d'])
  for rep in (1,3):
   init=track(Path('results/IPD-147-history-transfer')/f'{net}-{rep}-initial.txt')
   jobs.append((net,rep,m,scale,ref,table,graph,init,clock))
data={}
with ThreadPoolExecutor(max_workers=2) as pool:
 for job,code,path in pool.map(run,jobs):
  net,rep,m,scale,ref,table,graph,init,clock=job;truth=truths[net]
  final=Path(str(path)+'-final.txt')
  if final.exists():outputs[str(final)]=digest(final)
  completed=0
  for i in range(21):
   p=Path(str(path)+f'-{i}.bin')
   if not p.exists():continue
   outputs[str(p)]=digest(p);v=np.fromfile(p,dtype=np.float64)
   if len(v)!=30000*28 or not np.isfinite(v).all():continue
   v=v.reshape(30000,28);completed+=1
   phase.append(dict(network=net,index=i,repeat=rep,model=m,step=32,**measure(v,truth)))
   if i in (5,20):data[net,m,rep,i]=v
  status.append(dict(network=net,repeat=rep,model=m,scale=scale,status=code,completed=completed))
  write(out/'status.csv',status);write(out/'phase.csv',phase)
  (out/'outputs.partial.json').write_text(json.dumps(outputs,indent=2)+'\n')
  print('processed',net,m,rep,completed,flush=True)
for net in tuple(f'R{n}' for n in range(12,21)):
 truth=truths[net]
 for m,*_ in models:
  for i in (5,20):
   if not all((net,m,rep,i) in data for rep in (1,3)):continue
   q,mse=fit_scores(*temporal_design(data[net,m,1,i],data[net,m,3,i]),[.01],gram=True)
   rank=ranks(q[0],truth);np.savez_compressed(out/f'{net}-{i}-{m}.npz',scores=q,mse=mse,ranks=rank)
   ranksrows.append(dict(network=net,index=i,model=m,D=float(rank.mean())))
write(out/'metrics.csv',ranksrows)
for p in (Path('scripts/circuit_ipd153.cpp'),prior/'metrics.csv',prior/'phase.csv'):track(p)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
(out/'outputs.json').write_text(json.dumps(outputs,indent=2)+'\n')
assert len(status)==36
