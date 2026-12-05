"""Source-inspired symbolic switching; short scalar observations, not full CI/IS replication."""
import csv,json,hashlib,io,zipfile
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks
from src.evaluate import load
from src.topology import unique
from src.inspect_data import digest
p=Path('results/IPD-161-symbolic');p.mkdir(exist_ok=False)
inputs={};detail=[];summary=[]
def track(f):inputs[str(f)]=digest(f);return f
def analyze(v,domain,network,index,repeat):
 assert v.shape==(30000,28) and np.isfinite(v).all()
 key=dict(domain=domain,network=network,index=index,repeat=repeat)
 spectrum=abs(np.fft.rfft(v-v.mean(0),axis=0))**2
 peaks=10+np.argmax(spectrum[10:7501],axis=0)
 # mean of pairwise absolute differences, efficiently via ordering identity.
 sorted_v=np.sort(v,axis=1)
 error=sorted_v@(2*np.arange(28)-27)/(28*27/2)
 scale=np.ptp(v);assert scale>0
 error=error/scale
 m=dict(**key,peak_cycles=float(np.median(peaks)),mean_error=float(np.mean(error)))
 for threshold in (.01,.02,.05):
  e=error>threshold
  m['IS_'+str(threshold)]=.5*np.mean(e[1:]!=e[:-1])
  m['coherent_'+str(threshold)]=np.mean(~e)
 values={}
 for ch in range(28):
  y=v[:,ch];pk,_=find_peaks(y,distance=max(1,int(.6*30000/peaks[ch])),prominence=.2*y.std())
  pk=pk[(pk>=3000)&(pk<27000)];height=y[pk]
  for size in (50,100,200):
   n=len(height)//size;rate=None;symbols=[];status='ok'
   if n<2:status='short'
   elif np.max(height)<=0 or np.min(height)<0:status='nonpositive normalization'
   else:
    seq=height[:n*size]/np.max(height)
    bins=np.minimum((seq*6).astype(int),5).reshape(n,size)
    symbols=[int(np.sum(np.bincount(b,minlength=6)>2)) for b in bins]
    rate=float(np.mean(np.diff(symbols)!=0))
    values.setdefault(size,[]).append(rate)
   detail.append(dict(**key,channel=ch,peak_count=len(pk),window=size,windows=n,symbols=';'.join(map(str,symbols)),switch_rate=rate,status=status))
 for size in (50,100,200):
  a=values.get(size,[]);m[f'CI_{size}']=float(np.mean(a)) if a else None;m[f'valid_{size}']=len(a)
 summary.append(m)
def write(name,rows):
 with (p/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for n in range(1,21):
 net=f'R{n}'
 for i in (5,20,95):
  for rep in (1,3):
   f=unique(Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')/net,f'ST_{i}_{rep}.dat')
   analyze(load(track(f)),'measured',net,i,rep)
 print('old',net,flush=True)
for net in ('ER','SW'):
 f=track(Path('data/raw/ipd160')/f'TS_{net}.zip')
 with zipfile.ZipFile(f) as z:
  for i in range(101):
   v=np.loadtxt(io.BytesIO(z.read(f'ST_{i}.dat')))
   analyze(v,'external',net,i,0)
 print('external',net,flush=True)
for n in range(12,21):
 net=f'R{n}'
 for rep in (1,3):
  for domain,folder,model in [('original','ipd147','typical30'),('homogeneous','ipd155','homogeneous'),('constant','ipd157','constant')]:
   f=track(Path('data/raw')/folder/f'{net}-{model}-{rep}-20.bin')
   analyze(np.fromfile(f,dtype=np.float64).reshape(30000,28),domain,net,20,rep)
 print('simulation',net,flush=True)
assert len(summary)==376 and len(detail)==376*28*3
write('summary.csv',summary);write('symbols.csv',detail)
(p/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
