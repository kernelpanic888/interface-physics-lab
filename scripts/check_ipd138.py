import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfilt,sosfilt_zi,sosfiltfilt,find_peaks
from src.inspect_data import digest
out=Path('results/IPD-138-smooth-diode');out.mkdir(exist_ok=False)
raw=Path('data/raw/ipd138');raw.mkdir(exist_ok=False)
exe=raw/'circuit';subprocess.run(['c++','-O3','-std=c++17','scripts/circuit_ipd138.cpp','-o',str(exe)],check=True)
volts=np.array([.261658,.316062,.378238,.435233,.494819])
current=np.array([1,3,10,30,100])*1e-6
slope,intercept=np.polyfit(volts,np.log(current),1)
s=1/slope;Is=np.exp(intercept)
v=np.linspace(-12,12,24001);tables={};readback=[]
for name,shift in [('typical',0),('low_v',-.03),('high_v',.03)]:
 sat=Is*np.exp(-shift/s)
 def I(w):return sat*np.expm1(np.clip(w/s,-700,700))
 lo=np.full_like(v,-20);hi=np.full_like(v,20)
 for _ in range(90):
  w=(lo+hi)/2
  f=(v-w)/10000+(-9-w)/68000-I(w)
  lo=np.where(f>0,w,lo);hi=np.where(f>0,hi,w)
 w=(lo+hi)/2;cur=I(w);err=np.max(abs((v-w)/10000+(-9-w)/68000-cur))
 assert err<1e-12
 g=150000*cur;path=out/f'{name}.bin';g.tofile(path);tables[name]=path
 readback.append(dict(name=name,shift=shift,Is=sat,s=s,max_kcl_residual=float(err),g_at_2=float(g[14000]),g_at_2_5=float(g[14500])))
(out/'curve.json').write_text(json.dumps(dict(volts=volts.tolist(),current_A=current.tolist(),Is=Is,s=s,fit_voltage_residuals=(volts-s*np.log(current/Is)).tolist(),models=readback),indent=2)+'\n')
sos=butter(3,1500,fs=30000,output='sos')
rows=[];metrics=[];outputs={}
def corr(x,l):
 return float(np.corrcoef(x[:-l],x[l:])[0,1]) if len(x)>l+1 and min(x[:-l].std(),x[l:].std())>1e-12 else None
for seed,values in enumerate(((.1,.1,0),(1,-1,0),(-2,1,.1))):
 initial=out/f'initial-{seed}.txt';np.savetxt(initial,values)
 for steps in (32,64):
  for name,path in [('fixed', '-'),*tables.items()]:
   dest=raw/f'{name}-{seed}-{steps}.bin'
   q=subprocess.run([str(exe),str(path),str(initial),str(dest),str(steps)],capture_output=True,text=True)
   outputs[str(dest)]=digest(dest)
   written,n=map(int,q.stdout.strip().split(','))
   rows.append(dict(name=name,seed=seed,step=steps,status=q.returncode,written=written,last=n))
   if q.returncode!=0:continue
   y=np.fromfile(dest,dtype=np.float64).reshape(-1,3);assert len(y)==30000
   v2=y[:,1]
   for mode,x in [('raw',v2),('forward',sosfilt(sos,v2,zi=sosfilt_zi(sos)*v2[0])[0]),('zero_phase',sosfiltfilt(sos,v2))]:
    f=900+np.argmax(abs(np.fft.rfft(x-x.mean()))[900:1401])
    pk,_=find_peaks(x,distance=int(.6*30000/f),prominence=.2*x.std());pk=pk[(pk>=3000)&(pk<27000)]
    metrics.append(dict(name=name,seed=seed,step=steps,mode=mode,frequency=int(f),rms=float(x.std()),lag1=corr(x[pk],1),lag2=corr(x[pk],2),peaks=len(pk),maxv1=float(abs(y[:,0]).max())))
for name,r in [('status',rows),('metrics',metrics)]:
 with (out/f'{name}.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
inputs=[Path(x) for x in ('evidence/sources/1N4148/vishay.pdf','evidence/sources/PMC6961064-figures/fig4.jpg','results/IPD-88-cycle-alternation/metrics.csv','scripts/circuit_ipd138.cpp')]
(out/'inputs.json').write_text(json.dumps({str(p):digest(p) for p in inputs},indent=2)+'\n')
(out/'outputs.json').write_text(json.dumps(outputs,indent=2)+'\n')
print('fit',Is,s,'rows',len(rows),'failure',sum(x['status']!=0 for x in rows))
for name in ('fixed','typical','low_v','high_v'):
 for mode in ('raw','forward','zero_phase'):
  z=[x for x in metrics if x['name']==name and x['step']==64 and x['mode']==mode]
  print(name,mode,len(z),*[round(np.median([x[k] for x in z if x[k] is not None]),4) if any(x[k] is not None for x in z) else None for k in ('frequency','rms','lag1','lag2')])
