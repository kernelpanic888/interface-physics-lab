"""Raw full-signal half-band spatial-energy intervention on external matched states."""
import csv,json,io,zipfile
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.inspect_data import digest
from src.explanation import fit_scores,ranks,temporal_design
from src.local_geometry import local_candidates
from src.topology import decode_topology
out=Path('results/IPD-166-external-mode-transfer');out.mkdir(exist_ok=False)
inputs={};rows=[]
def track(p):inputs[str(p)]=digest(p);return p
refs=list(csv.DictReader(track(Path('results/IPD-160-external-analog/metrics.csv')).open()))
def metrics(v,truth,peak):
 N=len(v);f=np.arange(N//2+1);spec=np.fft.rfft(v-v.mean(0),axis=0);sig=abs(f-peak/2)<=max(1,peak/2*10/582)
 b=np.fft.irfft(spec*sig[:,None],n=N,axis=0);u=np.exp(1j*np.angle(hilbert(b,axis=0)[3000:-3000]));q=(u.conj().T@u/len(u)).real
 _,cand=local_candidates(truth);m=[(e,a,1/len(ps)) for e,ps in cand.items() for a in ps];e,a=(tuple(np.array([z[j] for z in m]).T) for j in (0,1));w=np.array([z[2] for z in m]);w/=w.sum()
 return float(w@(q[e]-q[a]))
def share(a,b):
 return np.sum(abs(a@b)**2)/np.sum(abs(a)**2)
def peak_and_mask(v):
 s=np.fft.rfft(v,axis=0);p=abs(s)**2
 k=10+int(np.argmax(np.median(p[10:7501],axis=1)));f=np.arange(len(s));mask=abs(f-k/2)<=max(1,k/2*10/582)
 return s,k,mask
for net,middle,strong in [('ER',1,15),('ER',2,15),('SW',3,19)]:
 truth,_=decode_topology(np.loadtxt(track(Path('data/raw/ipd160')/f'Adj_{net}.dat')))
 _,basis=np.linalg.eigh(np.diag(truth.sum(0))-truth)
 graph=basis[:,-7:]
 bases={str(seed):np.linalg.qr(np.random.default_rng(seed).normal(size=(28,7)))[0] for seed in range(16601,16609)}
 with zipfile.ZipFile(track(Path('data/raw/ipd160')/f'TS_{net}.zip')) as z:
  data={i:np.loadtxt(io.BytesIO(z.read(f'ST_{i}.dat'))) for i in (middle,strong)}
 spectra={i:peak_and_mask(v) for i,v in data.items()}
 for i,j in ((middle,strong),(strong,middle)):
  v=data[i];s,k,mask=spectra[i];a=s[mask];b=spectra[j][0][spectra[j][2]]
  before=share(a,graph);target=share(b,graph);delta=target-before
  designs=[('original',v,before,before,False,0.,0.),('identity',np.fft.irfft(s,n=30000,axis=0),before,before,False,0.,0.)]
  for name,q in [('graph',graph),*bases.items()]:
   high=(a@q)@q.T;low=a-high;frac=share(a,q);wanted=target if name=='graph' else frac+delta
   new=float(np.clip(wanted,0,1));clipped=new!=wanted
   assert 0<frac<1
   changed=high*np.sqrt(new/frac)+low*np.sqrt((1-new)/(1-frac))
   edited=s.copy();edited[mask]=changed
   newv=np.fft.irfft(edited,n=30000,axis=0);verify=np.fft.rfft(newv,axis=0)
   errenergy=abs(np.sum(abs(verify[mask])**2)/np.sum(abs(a)**2)-1)
   errout=np.max(abs(verify[~mask]-s[~mask]))/np.max(abs(s))
   assert errenergy<1e-12 and errout<1e-12 and abs(share(verify[mask],q)-new)<1e-12
   designs.append((name,newv,frac,new,clipped,errenergy,errout))
  for name,newv,frac,new,clipped,errenergy,errout in designs:
   margin=metrics(newv,truth,k);h=max(1,round(1164/k))
   for setting,lag in [('one_step',1),('period_scaled',h)]:
    for direction,tra,tes in [('forward',newv[:14000],newv[-14000:]),('reverse',newv[-14000:],newv[:14000])]:
     q,mse=fit_scores(*temporal_design(tra,tes,h=lag,g=lag),[.01],gram=True);rank=ranks(q[0],truth);D=rank.mean()
     ref=float(next(x['D'] for x in refs if x['network']==net and x['index']==str(i) and x['setting']==setting and x['direction']==direction))
     if name in ('original','identity'):np.testing.assert_allclose(D,ref,atol=1e-12,rtol=0)
     np.savez_compressed(out/f'{net}-{middle}-{i}-{name}-{setting}-{direction}.npz',scores=q,mse=mse,ranks=rank)
     rows.append(dict(network=net,middle=middle,recipient=i,donor=j,mode=name,setting=setting,direction=direction,D=D,delta_D=D-ref,margin=margin,share_before=frac,share_after=new,graph_target_delta=delta,clipped=int(clipped),energy_error=errenergy,outside_error=errout))
 print(net,middle,flush=True)
assert len(rows)==264
with (out/'metrics.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
