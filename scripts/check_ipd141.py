import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfilt
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
raw=Path('data/raw/ipd111');out=Path('results/IPD-141-frozen-gain');out.mkdir(exist_ok=False)
generated=Path('data/raw/ipd141');generated.mkdir(exist_ok=False)
exe=generated/'circuit'
subprocess.run(['c++','-O3','-std=c++17','scripts/circuit_ipd139.cpp','-o',str(exe)],check=True)
cal=json.loads(Path('results/IPD-80-zero-calibration/calibration.json').read_text())
cfg=json.loads(Path('results/IPD-111-parent-drive/calibration.json').read_text())
inputs={};outputs={};rows=[]
def track(p):
 inputs[str(p)]=digest(p);return p
def env(y,c,bw):return sosfilt(butter(2,bw,fs=30000,output='sos'),y*np.exp(-2j*np.pi*c*np.arange(30000)/30000))
t=np.arange(12)-5.5;par=(-1.)**np.arange(12);par-=t*(par@t)/(t@t);par/=np.linalg.norm(par)
def metrics(y,p):
 a,b=env(y,582,10),env(p,582,10)
 c=np.cos(np.angle(a[6000:27000])-np.angle(b[6000:27000])).reshape(70,300).mean(1)
 aa,bb=env(y,1164,20),env(p,1164,20)
 cc=float(np.mean(np.cos(np.angle(aa[6000:27000])-np.angle(bb[6000:27000]))))
 phi=np.unwrap(np.angle(bb))+2*np.pi*1164*np.arange(30000)/30000
 turn=np.floor((phi-np.pi)/(2*np.pi)).astype(int)
 cross=np.flatnonzero(np.diff(turn)==1)+1;cross=cross[(cross>=6000)&(cross<=27000)]
 good=(np.diff(cross)>=18)&(np.diff(cross)<=35);n=len(good)//12;valid=good[:n*12].reshape(n,12).all(1)
 def score(x):
  x=np.maximum.reduceat(x[cross[0]:cross[-1]],cross[:-1]-cross[0])[:n*12].reshape(n,12)[valid]
  x=x-x.mean(1,keepdims=True);x-=np.outer(x@t/(t@t),t)
  return x@par/np.maximum(np.linalg.norm(x,axis=1),1e-12)
 a,b=score(y),score(p);ok=(abs(a)>=.5)&(abs(b)>=.5)
 return dict(half=float(np.mean(c)),core=cc,occ=float(np.mean(c<=-.7)-np.mean(c>=.7)),parity=float(np.mean(ok&(a*b<0))-np.mean(ok&(a*b>0))),classified=float(ok.mean()))
def coremetrics(y,p):
 a,b=env(y,1164,20)[6000:27000],env(p,1164,20)[6000:27000]
 return dict(core=float(np.mean(np.cos(np.angle(a)-np.angle(b)))),gain=float(abs(np.vdot(b,a))/max(np.vdot(b,b).real,1e-20)))
def records(net,i,rep):
 n=int(net[1:]);z=load(track(unique(raw/net if n<=10 else Path('data/raw/ipd69')/net,'ST_0_1.dat')))
 f=900+np.argmax(abs(np.fft.rfft(z-z.mean(axis=0),axis=0))[900:1401],axis=0)
 truth,_=decode_topology(np.loadtxt(track(unique(Path('data/raw/ipd09/structure'),f'Net_{n}.dat'))))
 root=Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')
 v=(load(track(unique(root/net,f'ST_{i}_{rep}.dat')))-cfg[net]['mean'])*cfg[net]['gain']+cal['target_mean']
 for leaf in np.flatnonzero(truth.sum(1)==1):
  path=track(raw/f'{net}-{i}-{rep}-{leaf}-drive.bin');p=np.fromfile(path,dtype=np.float64)
  yield int(leaf),int(f[leaf]),path,p,v[:,leaf]
from concurrent.futures import ThreadPoolExecutor
def run(args):
 net,i,rep,model,ref,scale,record,seed,initial,tab=args
 leaf,f,path,p,measured=record
 dest=generated/f'{net}-{i}-{rep}-{leaf}-{seed}-{model}-{scale}.bin'
 q=subprocess.run([str(exe),'forced',str(path),str(initial),str(dest),str(i/100*scale),str(f/ref),'64','1e99',str(tab)],capture_output=True,text=True)
 sha=digest(dest)
 written,calls,o7,o8,o9,maxg=map(float,q.stdout.strip().split(','))
 y=np.fromfile(dest,dtype=np.float64).reshape(-1,3)
 ok=q.returncode==0 and len(y)==30000 and np.isfinite(y).all()
 key=dict(network=net,index=i,repeat=rep,leaf=leaf,seed=seed,model=model,ref=ref,scale=scale,status=0 if ok else q.returncode or -1)
 if ok:
  obs=coremetrics(y[:,1],p);ext=metrics(y[:,1],p);del ext['core']
 else:obs={k:None for k in ('core','gain')};ext={k:None for k in ('half','occ','parity','classified')}
 actual=coremetrics(measured,p);actual_ext=metrics(measured,p)
 row=dict(**key,**obs,**ext,actual_core=actual['core'],actual_gain=actual['gain'],actual_half=actual_ext['half'],actual_occ=actual_ext['occ'],actual_parity=actual_ext['parity'],maxg=maxg,over9=int(o9))
 return row,str(dest),sha
selection=track(Path('results/IPD-140-coupling-scale/selection.json'))
assert digest(selection)=='ff6ebd13d53eac20edf391d025f185a58498afbbb9cac87cc7c540edf2fcabb4'
scales=json.loads(selection.read_text())['selection']
assert scales=={'fixed':.75,'typical':.5}
models=[('fixed',1113),('typical',1130)]
initials=[track(Path('results/IPD-111-parent-drive')/f'initial-{k}.txt') for k in (0,1)]
tabs={'fixed':'-','typical':track(Path('results/IPD-138-smooth-diode/typical.bin'))}
with (out/'metrics.csv').open('w') as stream, ThreadPoolExecutor(max_workers=6) as pool:
 writer=None
 for n in range(2,21):
  if n==11:continue
  net=f'R{n}';jobs=[]
  for i in (5,20,95):
   for rep in (1,3):
    rec=list(records(net,i,rep))
    for m,ref in models:
     for r in rec:
      for seed in (0,1):jobs.append((net,i,rep,m,ref,scales[m],r,seed,initials[seed],tabs[m]))
  for row,path,sha in pool.map(run,jobs):
   outputs[path]=sha;rows.append(row)
   if writer is None:writer=csv.DictWriter(stream,fieldnames=row);writer.writeheader()
   writer.writerow(row)
  stream.flush()
  (out/'outputs.partial.json').write_text(json.dumps(outputs,indent=2)+'\n')
  print(net,len(rows),flush=True)
assert len(rows)==3024
for p in (Path('scripts/circuit_ipd139.cpp'),Path('results/IPD-138-smooth-diode/curve.json'),Path('results/IPD-80-zero-calibration/calibration.json'),Path('results/IPD-111-parent-drive/calibration.json')):track(p)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
(out/'outputs.json').write_text(json.dumps(outputs,indent=2)+'\n')
