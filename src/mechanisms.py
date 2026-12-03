"""IPD-11 preregistered descriptive decomposition and mechanistic controls."""
import argparse,csv,json,subprocess,platform,hashlib
from pathlib import Path
import numpy as np
import scipy
from scipy.signal import butter,sosfilt,sosfiltfilt
from scipy.stats import rankdata
from .explanation import fit_scores,temporal_design,ranks
from .topology import decode_topology,unique
from .local_geometry import local_candidates,local_rank
from .spectroscopy import append_rows
from .inspect_data import digest
ROOT=Path('results/IPD-11-20261203')
BIN=Path('data/processed/ipd11-circuit')

def parameters(seed,rep):
 rng=np.random.default_rng(np.random.SeedSequence([20261203,11,seed,rep]));x=rng.uniform(-.5,.5,15)
 wrng=np.random.default_rng(np.random.SeedSequence([20261203,11,seed,2]));w=1+wrng.uniform(-.01,.01,5)
 return x,w

def circuit(seed,rep,k,folder,sub=4,count=45000,full=False,sign=-1):
 x,w=parameters(seed,rep);inp=folder/'integration-input.bin';out=folder/'integration-output.bin';np.r_[x,w].astype('<f8').tofile(inp)
 subprocess.run([str(BIN),str(inp),str(out),str(k),str(sub),str(count),str(int(full)),str(sign)],check=True)
 result=np.fromfile(out,dtype='<f8').reshape(count,15 if full else 5);inp.unlink();out.unlink();return result

def filtered(x,kind):
 if kind=='none':return x.copy()
 sos=butter(3,1500,fs=30000,output='sos')
 return sosfilt(sos,x,axis=0) if kind=='causal' else sosfiltfilt(sos,x,axis=0)

def swap_attribution(a,b):
 # Four matched-pair wins: edge/alternative from reference or middle.
 def win(e,n):return (e>n).astype(float)+.5*(e==n)
 aa=win(a[:,0],a[:,1]);ba=win(b[:,0],a[:,1]);ab=win(a[:,0],b[:,1]);bb=win(b[:,0],b[:,1])
 # Weight equally across edges, equally across each edge's competitors.
 w=a[:,2];w=w/w.sum()
 edge=np.dot(w,.5*((ba-aa)+(bb-ab)));competitor=np.dot(w,.5*((ab-aa)+(bb-ba)))
 return float(edge),float(competitor),float(np.dot(w,bb-aa))

def comparison_values(q,truth):
 tri=np.triu_indices(len(q),1);z=np.zeros_like(q);z[tri]=rankdata(q[tri],method='average')/len(tri[0]);z=z+z.T
 _,cand=local_candidates(truth);return np.array([(z[e],z[n],1/len(v)) for e,v in cand.items() if v for n in v])

def decompose(out,meta):
 inputs=Path('results/IPD-10-20261203/real')
 for net in ('R11','R12','R13','R14'):
  f=unique(Path('data/raw/ipd09/structure'),f'Net_{net[1:]}.dat');meta['inputs'][str(f)]=digest(f);truth,_=decode_topology(np.loadtxt(f));_,cand=local_candidates(truth);vals={};dd={}
  for index in (3,5,7,15,20,25,90,95,100):
   f=inputs/f'{net}-{index}-baseline.npz';meta['inputs'][str(f)]=digest(f);saved=np.load(f);q=saved['scores'][1];vals[index]=comparison_values(q,truth);dd[index]=ranks(q,truth).mean()
   np.savez_compressed(out/f'{net}-{index}-source.npz',scores=q,mse=saved['mse'][:,1,:])
   tri=np.triu_indices(28,1)
   append_rows(out/'pairs.csv',[dict(network=net,index=index,i=int(i),j=int(j),edge=int(truth[i,j]),score=float(q[i,j])) for i,j in zip(*tri)])
   append_rows(out/'edges.csv',[dict(network=net,index=index,i=int(e[0]),j=int(e[1]),D=local_rank(q,e,v)) for e,v in cand.items() if v])
  for name,band in [('weak',(3,5,7)),('strong',(90,95,100))]:
   contributions=[swap_attribution(vals[i],vals[j]) for i in band for j in (15,20,25)];ec,nc,dc=np.mean(contributions,axis=0)
   assert abs(ec+nc-dc)<1e-12;assert abs(dc-(np.mean([dd[i] for i in (15,20,25)])-np.mean([dd[i] for i in band])))<1e-12
   append_rows(out/'attribution.csv',[dict(network=net,reference=name,edge_component=float(ec),competitor_component=float(nc),D_change=float(dc))])


def run_models(out,meta):
 adj=np.eye(5,k=1)+np.eye(5,k=-1)
 for model in ('linear','circuit_literal','circuit_sign_variant'):
  for seed in range(12):
   raw={};params={}
   for ki in range(11):
    k=ki/10
    if model=='linear':
     f=Path(f'results/IPD-10-20261203/toy/raw-seed-{seed}.npz');meta['inputs'][str(f)]=digest(f);archive=np.load(f);xs=[archive[f's{seed}_k{ki}_r{rep}'] for rep in (0,1)]
    else:
     try:
      xs=[circuit(seed,rep,k,out,sign=-1 if model=='circuit_literal' else 1) for rep in (0,1)]
     except subprocess.CalledProcessError as exc:
      append_rows(out/'failures.csv',[dict(model=model,seed=seed,k=k,exit_code=exc.returncode,status='unavailable; not a no-valley result')])
      for suffix in ('input','output'):
       f=out/f'integration-{suffix}.bin'
       if f.exists():f.rename(out/f'{model}-s{seed}-k{ki}-failed-{suffix}.bin')
      continue
     for rep in (0,1):raw[f'k{ki}_r{rep}']=xs[rep]
     if ki==0:
      for rep in (0,1):
       x,w=parameters(seed,rep);params[f'rep{rep}']={'initial':x.tolist(),'omega':w.tolist()}
    for kind in ('none','causal','forward_backward'):
     ys=[filtered(x,kind)[300:-20] if model=='linear' else filtered(x,kind)[15000:-20] for x in xs]
     scores,mse=fit_scores(*temporal_design(*ys,count=2000 if model=='linear' else 5000),[.01,1e-6])
     qvar=float(np.mean(np.var(ys[1],axis=1))/max(np.mean(np.var(ys[1],axis=0)),1e-12))
     for j,ridge in enumerate((.01,1e-6)):
      row=dict(model=model,seed=seed,k=k,filter=kind,ridge=ridge,D=float(ranks(scores[j],adj).mean()),spatial_variance_ratio=qvar,min_mse=float(mse[:,j,:].min()),max_mse=float(mse[:,j,:].max()))
      append_rows(out/'metrics.csv',[row])
     np.savez_compressed(out/f'{model}-s{seed}-k{ki}-{kind}.npz',scores=scores,mse=mse)
   if raw:np.savez_compressed(out/f'raw-{model}-seed-{seed}.npz',**raw);(out/f'{model}-parameters-{seed}.json').write_text(json.dumps(params,indent=2)+'\n')
   print(model,seed,flush=True);(out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')

def main():
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['decomposition','models']);args=p.parse_args();out=ROOT/args.mode;out.mkdir(parents=True,exist_ok=False)
 meta={'commit':subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'inputs':{},'protocol':'experiments/IPD-11/PROTOCOL.md','status':'running'}
 try:
  if args.mode=='decomposition':decompose(out,meta)
  else:
   meta['binary_sha256']=digest(BIN);meta['compiler']=subprocess.check_output(['clang++','--version'],text=True).splitlines()[0];run_models(out,meta)
  meta['status']='complete'
 except BaseException as e:meta.update(status='failed',error=repr(e));raise
 finally:(out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__':main()
