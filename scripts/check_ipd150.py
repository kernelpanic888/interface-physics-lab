"""Matched history phase-only transplantation, preserving every spectral magnitude."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.explanation import fit_scores,ranks,temporal_design
from src.local_geometry import local_candidates
from src.inspect_data import digest
out=Path('results/IPD-150-phase-transplant');out.mkdir(exist_ok=False)
inputs={};rows=[]
def track(p):inputs[str(p)]=digest(p);return p
def measure(v,truth):
 spec=np.fft.rfft(v,axis=0);power=np.sum(abs(spec)**2,axis=1);peak=900+np.argmax(power[900:1401])
 _,cand=local_candidates(truth);matches=[(e,a,1/len(ps)) for e,ps in cand.items() for a in ps]
 edges,alt=(tuple(np.array([m[j] for m in matches]).T) for j in (0,1))
 weights=np.array([m[2] for m in matches]);weights/=weights.sum()
 b=np.fft.irfft(spec*(abs(np.arange(len(spec))-peak/2)<=10)[:,None],n=30000,axis=0)
 p=np.exp(1j*np.angle(hilbert(b,axis=0)[3000:-3000]));q=(p.conj().T@p/len(p)).real
 return float(weights@(q[edges]-q[alt]))
ref={}
for mode,folder in [('ascending','IPD-147-history-transfer'),('constant','IPD-149-matched-control')]:
 for x in csv.DictReader(track(Path('results')/folder/'metrics.csv').open()):
  if x['index']=='20':ref[x['network'],mode]=float(x['D'])
for n in range(2,21):
 if n==11:continue
 net=f'R{n}';truth=np.loadtxt(track(Path('results/IPD-142-full-feedback')/f'{net}-adjacency.txt'))
 traces={}
 for mode in ('ascending','constant'):
  paths=[Path('data/raw/ipd147' if mode=='ascending' else 'data/raw/ipd149')/f"{net}-{'typical30' if mode=='ascending' else 'constant06'}-{rep}-20.bin" for rep in (1,3)]
  traces[mode]=np.array([np.fromfile(track(p),dtype=np.float64).reshape(30000,28) for p in paths])
 spec={k:np.fft.rfft(v,axis=1) for k,v in traces.items()}
 f=np.arange(15001);idx=(f>=500)&(f<=650)
 for recipient,donor in [('ascending','constant'),('constant','ascending')]:
  a=spec[recipient];b=spec[donor]
  perm=[('aligned',np.arange(28))]+[(str(seed),np.random.default_rng(seed).permutation(28)) for seed in (15001,15002,15003,15004)]
  designs=[('original',traces[recipient],0.,0.)]
  for mode,d,order in [('identity',a,np.arange(28))]+[(m,b,p) for m,p in perm]:
   phase=np.angle(d[:,idx][:,:,order]);phi=phase-phase[:,:,0:1]+np.angle(a[:,idx,0:1])
   edited=a.copy();edited[:,idx]=np.abs(a[:,idx])*np.exp(1j*phi)
   v=np.fft.irfft(edited,n=30000,axis=1);verify=np.fft.rfft(v,axis=1)
   scale=np.max(abs(a));errmag=np.max(abs(abs(verify)-abs(a)))/scale;errout=np.max(abs(verify[:,~idx]-a[:,~idx]))/scale
   assert errmag<1e-12 and errout<1e-12
   if mode=='identity':np.testing.assert_allclose(v,traces[recipient],atol=1e-11,rtol=1e-12)
   designs.append((mode,v,errmag,errout))
  for mode,v,errmag,errout in designs:
   q,mse=fit_scores(*temporal_design(*v),[.01],gram=True);rank=ranks(q[0],truth);D=float(rank.mean())
   if mode in ('original','identity'):np.testing.assert_allclose(D,ref[net,recipient],atol=1e-12,rtol=0)
   mm=[measure(w,truth) for w in v]
   np.savez_compressed(out/f'{net}-{recipient}-{mode}.npz',scores=q,mse=mse,ranks=rank)
   rows.append(dict(network=net,recipient=recipient,donor=donor,mode=mode,D=D,delta_D=D-ref[net,recipient],margin1=mm[0],margin3=mm[1],margin=np.mean(mm),magnitude_relative_error=errmag,outside_relative_error=errout))
 print(net,flush=True)
assert len(rows)==252
with (out/'metrics.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
