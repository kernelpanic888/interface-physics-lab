import csv,json,io,zipfile
from pathlib import Path
import numpy as np
from scipy.signal import hilbert,find_peaks
from src.inspect_data import digest
from src.evaluate import load
from src.topology import unique
out=Path('results/IPD-164-cross-apparatus');out.mkdir(exist_ok=False)
symbols=[];metrics=[];inputs={}
def track(p):inputs[str(p)]=digest(p);return p
def write(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def summarize(v,key):
 N=len(v);trim=N//10
 spec=np.fft.rfft(v-v.mean(0),axis=0);power=abs(spec)**2;median=np.median(power,axis=1)
 peak=10+int(np.argmax(median[10:N//4+1]));f=np.arange(len(spec))
 def pm(center,width):
  sig=(abs(f-center)<=width)
  b=np.fft.irfft(spec*sig[:,None],n=N,axis=0)
  u=np.exp(1j*np.angle(hilbert(b,axis=0)[trim:-trim]));q=(u.conj().T@u/len(u)).real;t=q[np.triu_indices(28,1)]
  return dict(order=float(np.mean(abs(u.mean(1)))),cos=float(t.mean()),negative_fraction=float(np.mean(t<0)),power=float(power[sig].sum()))
 half=pm(peak/2,max(1,peak/2*10/582));core=pm(peak,max(1,peak*20/1164))
 r=dict(**key,samples=N,peak_cycles=peak,half_to_core_power=half['power']/core['power'],**{'half_'+k:v for k,v in half.items()},**{'core_'+k:v for k,v in core.items()})
 del spec,power
 error=np.sort(v,axis=1)@(2*np.arange(28)-27)/(28*27/2)/np.ptp(v)
 r['mean_error']=float(error.mean())
 for t in (.01,.02,.05):
  b=error>t;r[f'IS_{t}']=float(.5*np.mean(b[1:]!=b[:-1]));r[f'coherent_{t}']=float(np.mean(~b))
 values={size:[] for size in (50,100,200)};lags={1:[],2:[]}
 for ch in range(28):
  y=v[:,ch];pks,_=find_peaks(y,distance=max(1,int(.6*N/peak)),prominence=.2*y.std());pks=pks[(pks>=trim)&(pks<N-trim)];h=y[pks]
  for lag in (1,2):
   if len(h)>lag+1 and min(h[:-lag].std(),h[lag:].std())>1e-12:lags[lag].append(float(np.corrcoef(h[:-lag],h[lag:])[0,1]))
  for size in values:
   n=len(h)//size;status='ok';rate=None;s=[]
   if n<2:status='short'
   elif h.min()<0 or h.max()<=0:status='nonpositive'
   else:
    bins=np.minimum((h[:n*size]/h.max()*6).astype(int),5).reshape(n,size)
    s=[int(np.sum(np.bincount(b,minlength=6)>2)) for b in bins]
    rate=float(np.mean(np.diff(s)!=0));values[size].append(rate)
   symbols.append(dict(**key,channel=ch,peak_count=len(h),window=size,symbols=';'.join(map(str,s)),rate=rate,status=status))
 for size,vals in values.items():r[f'CI_{size}']=float(np.mean(vals)) if vals else None;r[f'valid_{size}']=len(vals)
 for lag,vals in lags.items():r[f'peak_lag{lag}']=float(np.median(vals)) if vals else None
 return r

for n in range(1,21):
 net=f'R{n}'
 for i in (5,20,95):
  for rep in (1,3):
   f=track(unique(Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')/net,f'ST_{i}_{rep}.dat'))
   metrics.append(summarize(load(f),dict(domain='measured',network=net,index=i,repeat=rep)))
 print('measured',net,flush=True)
for net in ('ER','SW'):
 p=track(Path('data/raw/ipd160')/f'TS_{net}.zip')
 with zipfile.ZipFile(p) as z:
  for i in range(101):
   v=np.loadtxt(io.BytesIO(z.read(f'ST_{i}.dat')))
   metrics.append(summarize(v,dict(domain='analog',network=net,index=i,repeat=0)))
 print('analog',net,flush=True)
for n in range(12,21):
 net=f'R{n}'
 for i in (5,20,95):
  for rep in (1,3):
   for domain,folder,model in [('original','ipd147' if i<95 else 'ipd148','typical30'),('homogeneous','ipd155' if i<95 else 'ipd156','homogeneous')]+([('constant','ipd157','constant')] if i==20 else []):
    p=track(Path('data/raw')/folder/f'{net}-{model}-{rep}-{i}.bin')
    v=np.fromfile(p,dtype=np.float64).reshape(30000,28)
    metrics.append(summarize(v,dict(domain=domain,network=net,index=i,repeat=rep)))
 print('simulation',net,flush=True)
assert len(metrics)==448 and len(symbols)==448*28*3
write('baseline.csv',metrics);write('symbols.csv',symbols)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
