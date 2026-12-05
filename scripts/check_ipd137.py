import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfilt,sosfilt_zi,sosfiltfilt,find_peaks
from src.inspect_data import digest
out=Path('results/IPD-137-amplifier-rail');out.mkdir(exist_ok=False)
raw=Path('data/raw/ipd137');raw.mkdir(exist_ok=False)
exe=raw/'circuit';subprocess.run(['c++','-O3','-std=c++17','scripts/circuit_ipd137.cpp','-o',str(exe)],check=True)
sos=butter(3,1500,fs=30000,output='sos')
inputs={};outputs={};rows=[];metrics=[]
def track(p):inputs[str(p)]=digest(p);return p
def run(key,mode,drive,initial,k,ratio,step,cap):
 name='-'.join(str(v) for v in key.values())+f'-{step}-{cap}'
 dest=raw/(name+'.bin')
 q=subprocess.run([str(exe),mode,str(drive),str(initial),str(dest),str(k),str(ratio),str(step),str(cap)],capture_output=True,text=True)
 outputs[str(dest)]=digest(dest)
 written,calls,o7,o8,o9,maxg=map(float,q.stdout.strip().split(','))
 y=np.fromfile(dest,dtype=np.float64).reshape(-1,3)
 assert len(y)==int(written)
 rows.append(dict(**key,step=step,cap=cap,status=q.returncode,written=int(written),calls=int(calls),over7=int(o7),over8=int(o8),over9=int(o9),maxg=maxg,maxv1=float(np.max(abs(y[:,0]))) if len(y) else None,maxv2=float(np.max(abs(y[:,1]))) if len(y) else None,maxv3=float(np.max(abs(y[:,2]))) if len(y) else None))
 return y if q.returncode==0 and len(y)==30000 else None
def corr(x,l):
 return float(np.corrcoef(x[:-l],x[l:])[0,1]) if len(x)>l+1 and min(x[:-l].std(),x[l:].std())>1e-12 else None
for seed,v in enumerate(((.1,.1,0),(1,-1,0),(-2,1,.1))):
 initial=out/f'free-initial-{seed}.txt';np.savetxt(initial,v)
 for step in (32,64):
  for cap in (1e99,9,8,7):
   key=dict(kind='free',network='free',index=0,repeat=0,leaf=-1,seed=seed)
   y=run(key,'free','-',initial,0,1,step,cap)
   if y is None:continue
   v2=y[:,1]
   for m,x in [('raw',v2),('forward',sosfilt(sos,v2,zi=sosfilt_zi(sos)*v2[0])[0]),('zero_phase',sosfiltfilt(sos,v2))]:
    f=900+np.argmax(abs(np.fft.rfft(x-x.mean()))[900:1401])
    pk,_=find_peaks(x,distance=int(.6*30000/f),prominence=.2*x.std());pk=pk[(pk>=3000)&(pk<27000)]
    metrics.append(dict(seed=seed,step=step,cap=cap,mode=m,frequency=int(f),rms=float(x.std()),lag1=corr(x[pk],1),lag2=corr(x[pk],2),peaks=len(pk)))
source=Path('results/IPD-133-leaf-clock/metrics.csv')
for x in csv.DictReader(track(source).open()):
 if x['network'] not in ('R1','R11') or x['mode']!='nominal':continue
 net,i,rep,leaf,seed=[x[k] for k in ('network','index','repeat','leaf','seed')]
 key=dict(kind='forced',network=net,index=i,repeat=rep,leaf=leaf,seed=seed)
 drive=track(Path('data/raw/ipd111')/f'{net}-{i}-{rep}-{leaf}-drive.bin');initial=track(Path('results/IPD-111-parent-drive')/f'initial-{seed}.txt')
 run(key,'forced',drive,initial,int(i)/100,float(x['leaf_ratio']),64,1e99)
for name,r in [('status',rows),('uncoupled',metrics)]:
 with (out/f'{name}.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
for p in (Path('scripts/circuit_ipd137.cpp'),Path('results/IPD-88-cycle-alternation/metrics.csv'),Path('evidence/sources/PMC6961064-figures/fig4.jpg')):track(p)
for name,obj in [('inputs',inputs),('outputs',outputs)]:
 (out/f'{name}.json').write_text(json.dumps(obj,indent=2)+'\n')
assert len(rows)==192
