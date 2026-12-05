import csv,gzip,json
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfilt
from src.inspect_data import digest
out=Path('results/IPD-151-cycle-history');out.mkdir(exist_ok=False)
inputs={};status=[];rows=[]
def track(p):inputs[str(p)]=digest(p);return p
nets={f'R{n}' for n in range(2,21) if n!=11}
def envelope(y,center,bw=10):
    return sosfilt(butter(2,bw,fs=30000,output='sos'),y*np.exp(-2j*np.pi*center*np.arange(30000)/30000))
def analyze(y,p,key):
    b=envelope(p,1164,20)
    phi=np.unwrap(np.angle(b))+2*np.pi*1164*np.arange(30000)/30000
    turns=np.floor((phi-np.pi)/(2*np.pi)).astype(int)
    cross=np.flatnonzero(np.diff(turns)==1)+1
    cross=cross[(cross>=6000)&(cross<=27000)]
    if len(cross)<2:return 0
    starts,ends=cross[:-1],cross[1:]
    good=(ends-starts>=18)&(ends-starts<=35)
    def peaks(x):return np.maximum.reduceat(x[cross[0]:cross[-1]],starts-cross[0])
    a,b=np.diff(peaks(y)),np.diff(peaks(p));valid=good[:-1]&good[1:]
    if valid.sum()<100:return 0
    a=a/max(np.sqrt(np.mean(a[valid][:100]**2)),1e-8);b=b/max(np.sqrt(np.mean(b[valid][:100]**2)),1e-8)
    count=0
    for t in range(103,len(a)-1):
        if not valid[t-3:t+2].all():continue
        count+=1
        rows.append(dict(**key,cycle=t,**{f'a{j}':a[t-j] for j in range(4)},**{f'b{j}':b[t-j] for j in range(4)},target=a[t+1],parent_next=b[t+1]))
    return count

p=track(Path('results/IPD-129-cycle-response/blocks.csv.gz'))
with gzip.open(p,'rt') as src,gzip.open(out/'blocks.csv.gz','wt') as dst:
 reader=csv.DictReader(src);writer=csv.DictWriter(dst,fieldnames=reader.fieldnames);writer.writeheader()
 for row in reader:
  if row['network'] in nets and row['index']=='20' and row['mode']=='measured':writer.writerow(row)
 for n in range(2,21):
  if n==11:continue
  net=f'R{n}';truth=np.loadtxt(track(Path('results/IPD-142-full-feedback')/f'{net}-adjacency.txt'))
  for rep in (1,3):
   for mode in ('ascending','constant'):
    p=Path('data/raw/ipd147' if mode=='ascending' else 'data/raw/ipd149')/f"{net}-{'typical30' if mode=='ascending' else 'constant06'}-{rep}-20.bin"
    v=np.fromfile(track(p),dtype=np.float64).reshape(30000,28)
    for leaf in np.flatnonzero(truth.sum(1)==1):
     parent,=np.flatnonzero(truth[leaf]);key=dict(network=net,index=20,repeat=rep,leaf=int(leaf),parent=int(parent),mode=mode,seed=-1)
     rows=[];count=analyze(v[:,leaf],v[:,parent],key);assert count==len(rows)
     writer.writerows(rows);status.append(dict(**key,count=count))
  print(net,flush=True)
with (out/'status.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=status[0]);w.writeheader();w.writerows(status)
(out/'source-inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
