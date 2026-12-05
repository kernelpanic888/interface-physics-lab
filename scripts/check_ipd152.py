import csv,json,subprocess,itertools
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.signal import butter,sosfilt,sosfilt_zi,sosfiltfilt,find_peaks
from src.inspect_data import digest
from src.evaluate import load
out=Path('results/IPD-152-zero-calibration');out.mkdir(exist_ok=False)
raw=Path('data/raw/ipd152');raw.mkdir(exist_ok=False)
exe=raw/'circuit';subprocess.run(['c++','-O3','-std=c++17','scripts/circuit_ipd152.cpp','-o',str(exe)],check=True)
inputs={};outputs={}
def track(p):inputs[str(p)]=digest(p);return p
base=Path('results/IPD-138-smooth-diode');tables={m:track(base/f'{m}.bin') for m in ('typical','low_v','high_v')}
inits=[track(base/f'initial-{n}.txt') for n in range(3)]
sos=butter(3,1500,fs=30000,output='sos')
def corr(x,l):
 return float(np.corrcoef(x[:-l],x[l:])[0,1]) if len(x)>l+1 and min(x[:-l].std(),x[l:].std())>1e-12 else None
def measure(x):
 f=900+np.argmax(abs(np.fft.rfft(x-x.mean()))[900:1401])
 pk,_=find_peaks(x,distance=int(.6*30000/f),prominence=.2*x.std());pk=pk[(pk>=3000)&(pk<27000)]
 return dict(frequency=int(f),rms=float(x.std()),lag1=corr(x[pk],1),lag2=corr(x[pk],2),peaks=len(pk),period_cv=float(np.diff(pk).std()/np.diff(pk).mean()) if len(pk)>2 else None)
def run(job):
 m,rc,zrate,seed=job;p=raw/f'{m}-{rc}-{zrate}-{seed}.bin'
 q=subprocess.run([str(exe),str(tables[m]),str(inits[seed]),str(p),'64',str(rc),str(zrate)],capture_output=True,text=True)
 written,last=map(int,q.stdout.strip().split(','))
 r=dict(diode=m,RC=rc,zrate=zrate,seed=seed,status=q.returncode,written=written,last=last)
 v=np.fromfile(p,dtype=np.float64)
 rows=[]
 if q.returncode==0:
  assert len(v)==90000 and np.isfinite(v).all()
  x=v.reshape(-1,3)[:,1]
  for mode,y in [('raw',x),('forward',sosfilt(sos,x,zi=sosfilt_zi(sos)*x[0])[0]),('zero_phase',sosfiltfilt(sos,x))]:
   rows.append(dict(**{k:r[k] for k in ('diode','RC','zrate','seed')},mode=mode,**measure(y)))
 return r,rows,str(p),digest(p)
def write(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
jobs=list(itertools.product(tables,(54,56,58,60,62),(.8,.9,1.,1.1,1.2),range(3)));assert len(jobs)==225
status=[];metrics=[]
with ThreadPoolExecutor(max_workers=6) as pool:
 for x,rs,p,h in pool.map(run,jobs):
  status.append(x);metrics.extend(rs);outputs[p]=h
write('status.csv',status);write('metrics.csv',metrics)
observed=[]
for n in range(11,21):
 for rep in (1,3):
  p=track(Path('data/raw/ipd69')/f'R{n}'/f'ST_0_{rep}.dat')
  v=load(p)
  for ch in range(28):observed.append(dict(network=f'R{n}',repeat=rep,channel=ch,**measure(v[:,ch])))
write('observed.csv',observed)
fields=('lag1','lag2','frequency','rms','period_cv')
states=[]
for m,rc,zrate in sorted(set(j[:3] for j in jobs)):
 a=[x for x in metrics if x['mode']=='raw' and (x['diode'],x['RC'],x['zrate'])==(m,rc,zrate)]
 if len(a)!=3 or any(x[k] is None for x in a for k in fields):continue
 states.append(dict(diode=m,RC=rc,zrate=zrate,**{k:np.mean([x[k] for x in a]) for k in fields},**{k+'_seed_sd':np.std([x[k] for x in a]) for k in fields}))
write('states.csv',states)
nom=next(x for x in states if (x['diode'],x['RC'],x['zrate'])==('typical',58,1.))
sel=[]
for x in observed:
 if x['repeat']!=1:continue
 y=next(q for q in observed if q['network']==x['network'] and q['channel']==x['channel'] and q['repeat']==3)
 def dist(a,b):return np.linalg.norm([a[k]-b[k] for k in ('lag1','lag2')])
 best=min(states,key=lambda q:dist(x,q))
 r=dict(network=x['network'],channel=x['channel'],diode=best['diode'],RC=best['RC'],zrate=best['zrate'],train_distance=dist(x,best),heldout_distance=dist(y,best),nominal_heldout_distance=dist(y,nom),reproducibility_distance=dist(x,y))
 for k in fields:
  r.update({k+'_train':x[k],k+'_heldout':y[k],k+'_selected':best[k],k+'_nominal':nom[k],k+'_seed_sd':best[k+'_seed_sd']})
 sel.append(r)
write('selection.csv',sel)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n');(out/'outputs.json').write_text(json.dumps(outputs,indent=2)+'\n')
assert len(status)==225 and len(sel)==280
print('valid states',len(states),'failures',sum(x['status']!=0 for x in status))
print('mean errors',{k:np.mean([x[k] for x in sel]) for k in ('train_distance','heldout_distance','nominal_heldout_distance','reproducibility_distance')})
