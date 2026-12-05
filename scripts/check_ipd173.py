import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.inspect_data import digest
from src.evaluate import load
from src.topology import unique
out=Path('results/IPD-173-group-memory');out.mkdir(exist_ok=False)
inputs={};rows=[];pairs={};stats=[]
def track(p):inputs[str(p)]=digest(p);return p
def pair(v,key):
 N=len(v);trim=N//10;spec=np.fft.rfft(v-v.mean(0),axis=0);p=np.median(abs(spec)**2,axis=1);peak=10+int(np.argmax(p[10:N//4+1]));f=np.arange(len(spec))
 def ph(center,width):
  b=np.fft.irfft(spec*(abs(f-center)<=width)[:,None],n=N,axis=0)
  return np.exp(1j*np.angle(hilbert(b,axis=0)[trim:-trim:30]))
 h=ph(peak/2,max(1,peak/2*10/582));c=ph(peak,max(1,peak*20/1164));axis=(h*h).mean(1)
 ok=(abs(c.mean(1))>=.75)&(abs(h.mean(1))<=.35)&(abs(axis)>=.75)
 spin=np.where((h*np.exp(-.5j*np.angle(axis))[:,None]).real>=0,1.,-1.)
 adj=ok[1:]&ok[:-1];diff=np.mean(spin[1:]!=spin[:-1],axis=1);dist=np.minimum(diff,1-diff)[adj]
 M=(spin[ok].T@spin[ok]/ok.sum()) if ok.any() else np.full((28,28),np.nan)
 stats.append(dict(zip(('domain','network','repeat','history','window'),key))|dict(valid=int(ok.sum()),samples=len(ok),adjacent_valid=int(adj.sum()),mean_hamming=float(dist.mean()) if len(dist) else None,any_change_fraction=float(np.mean(dist>0)) if len(dist) else None))
 pairs[key]=M[np.triu_indices(28,1)]
 np.savez_compressed(out/('-'.join(map(str,key))+'.npz'),pair=M,valid=ok,spin=spin)
def corr(a,b):
 if not np.isfinite(a).all() or not np.isfinite(b).all() or min(a.std(),b.std())<1e-12:return None
 return float(np.corrcoef(a,b)[0,1])
for n in range(12,21):
 net=f'R{n}'
 for rep in (1,3):
  for history,folder,model in [('ascending','ipd155','homogeneous'),('constant','ipd157','constant')]:
   p=track(Path('data/raw')/folder/f'{net}-{model}-{rep}-20.bin')
   pair(np.fromfile(p,dtype=np.float64).reshape(30000,28),('model',net,rep,history,-1))
   for w in (0,9,19,29):
    p=track(Path('data/raw/ipd172')/f'{net}-{history}-{rep}-{w}.bin')
    pair(np.fromfile(p,dtype=np.float64).reshape(30000,28),('model',net,rep,history,w))
 for rep in (1,3):
  for history in ('ascending','constant'):
   other='constant' if history=='ascending' else 'ascending'
   for w in (0,9,19,29):
    a=pairs['model',net,rep,history,w];own=corr(a,pairs['model',net,rep,history,-1]);control=corr(a,pairs['model',net,rep,other,-1])
    rows.append(dict(network=net,repeat=rep,history=history,window=w,own_corr=own,other_corr=control,delta=own-control if own is not None and control is not None else None))
for n in range(1,21):
 net=f'R{n}'
 for rep in (1,3):
  p=track(unique(Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')/net,f'ST_20_{rep}.dat'))
  pair(load(p),('measured',net,rep,'independent',-1))
measured=[dict(network=f'R{n}',independent_repeat_corr=corr(pairs['measured',f'R{n}',1,'independent',-1],pairs['measured',f'R{n}',3,'independent',-1])) for n in range(1,21)]
def write(name,items):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=items[0]);w.writeheader();w.writerows(items)
assert len(stats)==220 and len(rows)==144
write('within.csv',stats);write('memory.csv',rows);write('measured-repeat.csv',measured)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
for w in (0,9,19,29):
 for h in ('ascending','constant'):
  a=[x for x in rows if x['window']==w and x['history']==h and x['delta'] is not None]
  print(w,h,'valid',len(a),'own/other/delta',*[np.mean([x[k] for x in a]) if a else None for k in ('own_corr','other_corr','delta')],'positive',sum(x['delta']>0 for x in a))
print('measured independent mean',np.mean([x['independent_repeat_corr'] for x in measured if x['independent_repeat_corr'] is not None]))
