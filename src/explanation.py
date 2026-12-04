"""IPD-10 fixed diagnostic controls. No unseen physical networks."""
import argparse, json, subprocess, platform
from pathlib import Path
import numpy as np
from .conditioning import RIDGES, design, INDICES
from .topology import EPS, unique, decode_topology
from .evaluate import load
from .inspect_data import digest
from .local_geometry import local_candidates, local_rank
from .spectroscopy import append_rows


def fit_scores(a,b,c,d,ridges,gram=False):
    n=b.shape[1]; cols=np.arange(a.shape[1]); ms=[]
    width, remainder = divmod(a.shape[1], n)
    if not width or remainder:
        raise ValueError("Predictors must have equal feature counts per source")
    for removed in range(-1,n):
        keep=cols if removed<0 else cols[cols//width!=removed]
        x=a[:,keep]; z=c[:,keep]
        if gram:
            g=x.T@x/len(x); h=x.T@b/len(x)
            gt=z.T@z/len(z); ht=z.T@d/len(z); yy=np.mean(d*d,axis=0)
        else:
            u,s,v=np.linalg.svd(x,full_matrices=False); ub=u.T@b
        values=[]
        for ridge in ridges:
            if gram:
                w=np.linalg.solve(g+ridge*np.eye(len(g)),h)
                mse=yy-2*np.sum(w*ht,axis=0)+np.sum(w*(gt@w),axis=0)
            else:
                f=(np.divide(1,s,out=np.zeros_like(s),where=s>s[0]*1e-12) if ridge==0 else s/(s*s+len(x)*ridge))
                w=(v.T*f)@ub; mse=np.mean((d-z@w)**2,axis=0)
            values.append(mse)
        ms.append(values)
    ms=np.array(ms); scores=[]
    for k in range(len(ridges)):
        q=np.log(np.maximum(ms[1:,k,:].T,EPS)/np.maximum(ms[0,k,:],EPS)[:,None]); q=(q+q.T)/2; np.fill_diagonal(q,0); scores.append(q)
    return np.array(scores),ms


def temporal_design(train,test,h=1,g=1,stride=1,count=5000):
    mu=train.mean(0); scale=np.maximum(train.std(0),EPS)
    train=(train-mu)/scale; test=(test-mu)/scale
    anchors=np.arange(20,len(train)); span=(count-1)*stride
    start=(int(anchors[0])+int(anchors[-1])-span)//2
    idx=start+np.arange(count)*stride
    if idx[0]<20 or idx[-1]>=len(train): raise ValueError('Training grid outside record')
    ti=np.arange(20,len(test))
    def xy(x,i): return np.stack((x[i-h],x[i-h-g]),axis=-1).reshape(len(i),-1),x[i]
    a,b=xy(train,idx); c,d=xy(test,ti); am=a.mean(0); bm=b.mean(0)
    return a-am,b-bm,c-am,d-bm


def ranks(q,truth):
    _,cand=local_candidates(truth)
    return np.array([local_rank(q,e,v) for e,v in cand.items() if v])


def toy(seed,k):
    adj=np.eye(5,k=1)+np.eye(5,k=-1); lap=np.diag(adj.sum(0))-adj
    f=.9*(np.eye(5)-k*lap/np.linalg.eigvalsh(lap)[-1]); trajectories=[]; noises=[]
    for rep in (0,1):
        rng=np.random.default_rng(np.random.SeedSequence([20261203,seed,rep])); process=rng.normal(size=(8000,5)); x=np.zeros_like(process)
        for t in range(1,len(x)): x[t]=f@x[t-1]+process[t]
        trajectories.append(x[1000:]); noises.append(rng.normal(size=(7000,5)))
    return adj,trajectories,noises

SETTINGS={'baseline':(1,1,1,0,.01),'row_stride3':(1,1,3,0,.01),'row_stride5':(1,1,5,0,.01),'history_gap5':(1,5,1,0,.01),'history_gap15':(1,15,1,0,.01),'horizon5':(5,1,1,0,.01)}
TOY_SETTINGS={k:v for k,v in SETTINGS.items() if k not in ('row_stride5','history_gap15')}
TOY_SETTINGS.update(noise1=(1,1,1,1,.01),ridge_small=(1,1,1,0,1e-6))

def main():
    p=argparse.ArgumentParser(); p.add_argument('--mode',choices=['audit','real','toy'],required=True); p.add_argument('--data',type=Path,default=Path('data/raw/ipd09')); p.add_argument('--out',type=Path,required=True); args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    meta={'mode':args.mode,'commit':subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),'python':platform.python_version(),'numpy':np.__version__,'inputs':{},'protocol':'experiments/IPD-10/PROTOCOL.md'}
    try:
        if args.mode in ('audit','real'):
            for network in ('R11','R12','R13','R14'):
                f=unique(args.data/'structure',f'Net_{network[1:]}.dat'); meta['inputs'][str(f)]=digest(f); truth,_=decode_topology(np.loadtxt(f))
                for index in ((0,5,20,95) if args.mode=='audit' else INDICES[1:]):
                    records=[]
                    for rep in (1,3):
                        f=unique(args.data/network,f'ST_{index}_{rep}.dat');meta['inputs'][str(f)]=digest(f); records.append(load(f))
                    if args.mode=='audit':
                        abcd=design(*records); qs,ms=fit_scores(*abcd,RIDGES); qg,mg=fit_scores(*abcd,RIDGES[1:],gram=True)
                        np.savez_compressed(args.out/f'{network}-{index}-audit.npz',svd_scores=qs,svd_mse=ms,gram_scores=qg,gram_mse=mg)
                        for j,ridge in enumerate(RIDGES[1:]):
                            rs=ranks(qs[j+1],truth); rg=ranks(qg[j],truth)
                            row=dict(network=network,index=index,ridge=ridge,mse_max_difference=float(np.max(np.abs(ms[:,j+1]-mg[:,j]))),score_max_difference=float(np.max(np.abs(qs[j+1]-qg[j]))),svd_D=float(rs.mean()),gram_D=float(rg.mean()),rank_max_difference=float(np.max(np.abs(rs-rg))))
                            row['flagged']=row['mse_max_difference']>1e-9 or row['score_max_difference']>1e-7 or abs(row['svd_D']-row['gram_D'])>1e-9
                            append_rows(args.out/'metrics.csv',[row])
                        np.savez_compressed(args.out/f'{network}-{index}-ranks.npz',svd=np.array([ranks(q,truth) for q in qs]),gram=np.array([ranks(q,truth) for q in qg]))
                    else:
                        for name,(h,g,stride,_,_) in SETTINGS.items():
                            qs,ms=fit_scores(*temporal_design(*records,h,g,stride),[1e-6,.01])
                            for j,ridge in enumerate((1e-6,.01)):
                                append_rows(args.out/'metrics.csv',[dict(network=network,index=index,setting=name,ridge=ridge,D=float(ranks(qs[j],truth).mean()))])
                            np.savez_compressed(args.out/f'{network}-{index}-{name}.npz',scores=qs,mse=ms)
                    print(args.mode,network,index,flush=True)
                    (args.out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
        else:
            raw={}
            for seed in range(20):
                for ki in range(11):
                    truth,records,noises=toy(seed,ki/10)
                    for rep in (0,1): raw[f's{seed}_k{ki}_r{rep}']=records[rep]
                    # Noises reproducible from seed; also retain the exact generated arrays.
                    for rep in (0,1): raw[f'noise_s{seed}_k{ki}_r{rep}']=noises[rep]
                    for name,(h,g,stride,noise,ridge) in TOY_SETTINGS.items():
                        measured=[x+noise*z for x,z in zip(records,noises)]
                        qs,ms=fit_scores(*temporal_design(*measured,h,g,stride,count=2000),[ridge])
                        append_rows(args.out/'metrics.csv',[dict(seed=seed,k=ki/10,setting=name,ridge=ridge,D=float(ranks(qs[0],truth).mean()))])
                        np.savez_compressed(args.out/f's{seed}-k{ki}-{name}.npz',scores=qs,mse=ms)
                # Separate per-seed archives bound memory, retain raw trajectories.
                np.savez_compressed(args.out/f'raw-seed-{seed}.npz',**raw); raw={}
                print('toy',seed,flush=True)
            meta['generator']='F=.9*(I-k*L/lambda_max(L)); normal independent process noise; seed [20261203,seed,rep]'
        meta['status']='complete'
    except BaseException as exc:
        meta.update(status='failed',error=repr(exc)); raise
    finally: (args.out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__':main()
