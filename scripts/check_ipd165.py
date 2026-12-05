"""Fixed second-moment diagnostic across original, analog, hybrid and model."""
import csv,json,io,zipfile,zlib,hashlib,itertools
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.inspect_data import digest
from src.evaluate import load
from src.topology import unique
out=Path('results/IPD-165-antipodal');out.mkdir(exist_ok=False)
rows=[];sensitivity=[];inputs={}
def track(p):inputs[str(p)]=digest(p);return p
def write(name,items):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=items[0]);w.writeheader();w.writerows(items)
def measure(v,key):
 N=len(v);trim=N//10
 spec=np.fft.rfft(v-v.mean(0),axis=0);med=np.median(abs(spec)**2,axis=1)
 peak=10+int(np.argmax(med[10:N//4+1]));f=np.arange(len(spec))
 def moments(center,width):
  b=np.fft.irfft(spec*(abs(f-center)<=width)[:,None],n=N,axis=0)
  p=np.exp(1j*np.angle(hilbert(b,axis=0)[trim:-trim]))
  return np.abs(p.mean(1)),np.abs((p*p).mean(1))
 hc,h2=moments(peak/2,max(1,peak/2*10/582));core,_=moments(peak,max(1,peak*20/1164))
 row=dict(**key,peak_cycles=peak,core_order=core.mean(),half_order=hc.mean(),half_second=h2.mean(),core_median=np.median(core),half_median=np.median(hc),half_second_median=np.median(h2),joint_fraction=np.mean((core>=.75)&(hc<=.35)&(h2>=.75)))
 rows.append(row)
 for a,b,c in itertools.product((.75,.9),(.2,.35),(.75,.9)):
  sensitivity.append(dict(**key,core_threshold=a,half_first_max=b,half_second_min=c,fraction=np.mean((core>=a)&(hc<=b)&(h2>=c))))
for n in range(1,21):
 net=f'R{n}'
 for i in (5,20,95):
  for rep in (1,3):
   f=track(unique(Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')/net,f'ST_{i}_{rep}.dat'))
   measure(load(f),dict(domain='measured',network=net,index=i,repeat=rep))
for net in ('ER','SW'):
 p=track(Path('data/raw/ipd160')/f'TS_{net}.zip')
 with zipfile.ZipFile(p) as z:
  for i in range(101):
   measure(np.loadtxt(io.BytesIO(z.read(f'ST_{i}.dat'))),dict(domain='analog',network=net,index=i,repeat=0))
 print('analog',net,flush=True)
for n in range(12,21):
 net=f'R{n}'
 for i in (5,20,95):
  for rep in (1,3):
   for domain,folder,model in [('original','ipd147' if i<95 else 'ipd148','typical30'),('homogeneous','ipd155' if i<95 else 'ipd156','homogeneous')]+([('constant','ipd157','constant')] if i==20 else []):
    p=track(Path('data/raw')/folder/f'{net}-{model}-{rep}-{i}.bin')
    measure(np.fromfile(p,dtype=np.float64).reshape(30000,28),dict(domain=domain,network=net,index=i,repeat=rep))
 print('simulation',net,flush=True)
p=Path('results/IPD-163-hybrid-range')
m=list(csv.DictReader(track(p/'members.csv').open()));g=list(csv.DictReader(track(p/'ranges.csv').open()))
for x in m:
 a=sorted([q for q in g if q['network']==x['network'] and q['index']==x['index'] and q['label']=='payload'],key=lambda q:int(q['part']))
 chunks=[]
 for q in a:
  v=Path(q['path']).read_bytes();assert hashlib.sha256(v).hexdigest()==q['sha256'];chunks.append(v)
 c=b''.join(chunks);assert hashlib.sha256(c).hexdigest()==x['compressed_sha256']
 b=zlib.decompress(c,-15);assert hashlib.sha256(b).hexdigest()==x['uncompressed_sha256'] and f'{zlib.crc32(b)&0xffffffff:08x}'==x['crc32'] and len(b)==int(x['uncompressed_size'])
 v=np.loadtxt(io.BytesIO(b));assert v.shape==(500000,28)
 measure(v,dict(domain='hybrid',network=x['network'],index=int(x['index']),repeat=0))
 print('hybrid',x['network'],x['index'],flush=True)
assert len(rows)==474 and len(sensitivity)==3792
write('metrics.csv',rows);write('thresholds.csv',sensitivity)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
