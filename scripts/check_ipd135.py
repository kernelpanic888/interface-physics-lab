import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfilt,sosfilt_zi,sosfiltfilt,sosfreqz
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
raw=Path('data/raw/ipd111');out=Path('results/IPD-135-filtered-drive');out.mkdir(exist_ok=False)
generated=Path('data/raw/ipd135');generated.mkdir(exist_ok=False)
exe=generated/'circuit'
subprocess.run(['c++','-O3','-std=c++17','scripts/circuit_ipd111.cpp','-o',str(exe)],check=True)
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
sos=butter(3,1500,fs=30000,output='sos')
_,H=sosfreqz(sos,worN=np.fft.rfftfreq(30000,1/30000),fs=30000)
def filtered(y,mode):
    return sosfilt(sos,y,zi=sosfilt_zi(sos)*y[0])[0] if mode=='forward' else sosfiltfilt(sos,y)
for n in (1,11):
 net=f'R{n}'
 z=load(track(unique(raw/net if n<=10 else Path('data/raw/ipd69')/net,'ST_0_1.dat')))
 f=900+np.argmax(abs(np.fft.rfft(z-z.mean(axis=0),axis=0))[900:1401],axis=0)
 truth,_=decode_topology(np.loadtxt(track(unique(Path('data/raw/ipd09/structure'),f'Net_{n}.dat'))))
 for i in (5,20,95):
  for rep in (1,3):
   for leaf in np.flatnonzero(truth.sum(1)==1):
    path=track(raw/f'{net}-{i}-{rep}-{leaf}-drive.bin');p=np.fromfile(path,dtype=np.float64)
    ratio=float(f[leaf]/cal['target_peak'])
    key=dict(network=net,index=i,repeat=rep,leaf=int(leaf),frequency=int(f[leaf]),leaf_ratio=ratio)
    for mode,resp in [('forward',H),('zero_phase',abs(H)**2)]:
     for lam in (1e-2,1e-4,1e-6):
      restored=np.fft.irfft(np.fft.rfft(p)*resp.conj()/(abs(resp)**2+lam),n=30000)
      dpath=generated/f'{net}-{i}-{rep}-{leaf}-{mode}-{lam}-drive.bin';restored.tofile(dpath);outputs[str(dpath)]=digest(dpath)
      res=float(np.linalg.norm((filtered(restored,mode)-p)[6000:27000])/max(np.linalg.norm(p[6000:27000]),1e-12))
      for seed in (0,1):
       initial=track(Path('results/IPD-111-parent-drive')/f'initial-{seed}.txt')
       dest=generated/f'{net}-{i}-{rep}-{leaf}-{mode}-{lam}-{seed}.bin'
       code=subprocess.run([str(exe),str(dpath),str(initial),str(dest),str(i/100),str(ratio),'64']).returncode
       outputs[str(dest)]=digest(dest)
       y=np.fromfile(dest,dtype=np.float64)
       ok=code==0 and len(y)==30000 and np.isfinite(y).all()
       rows.append(dict(**key,seed=seed,filter=mode,lambda_=lam,parent_error=res,status=0 if ok else code or -1,**(metrics(filtered(y,mode),p) if ok else {k:None for k in ('half','core','occ','parity','classified')})))
  print(net,i,flush=True)
assert len(rows)==1008
with (out/'metrics.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
(out/'outputs.json').write_text(json.dumps(outputs,indent=2)+'\n')
