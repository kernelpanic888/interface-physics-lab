"""IPD-09 fixed-grid numerical audit; no topology supplied to predictors."""
import argparse, csv, json, subprocess, platform
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, rankdata
from sklearn.covariance import LedoitWolf
from .baseline import lagged
from .evaluate import load
from .topology import EPS, unique, decode_topology, prediction_scores, ranking_metrics
from .local_geometry import local_candidates, local_rank, plv_matrix
from .spectroscopy import conditional_variant, append_rows
from .inspect_data import digest
INDICES=(0,3,5,7,15,20,25,90,95,100)
RIDGES=(0,1e-6,1e-4,.001,.01,.1,1.)

def design(train,test):
    mu=train.mean(0); scale=np.maximum(train.std(0),EPS)
    a,b=lagged((train-mu)/scale,2); c,d=lagged((test-mu)/scale,2)
    a=a.reshape(len(a),-1); c=c.reshape(len(c),-1)
    am=a.mean(0); bm=b.mean(0)
    return a-am,b-bm,c-am,d-bm

def svd_fit(a,b,ridge):
    u,s,vt=np.linalg.svd(a,full_matrices=False)
    if ridge==0:
        f=np.divide(1,s,out=np.zeros_like(s),where=s>s[0]*1e-12)
    else: f=s/(s*s+len(a)*ridge)
    return (vt.T*f)@(u.T@b)

def zero_scores(a,b,c,d):
    n=b.shape[1]; cols=np.arange(a.shape[1])
    def mse(k):
        w=svd_fit(a[:,k],b,0)
        return np.maximum(np.mean((d-c[:,k]@w)**2,axis=0),EPS)
    full=mse(cols); q=np.zeros((n,n))
    for j in range(n): q[:,j]=np.log(mse(cols[cols//2!=j])/full)
    q=(q+q.T)/2; np.fill_diagonal(q,0)
    return q

def controls(test):
    r=rankdata(test,axis=0); sp=np.abs(np.corrcoef(r,rowvar=False))
    # Standardize to remove marginal scale effects for precision shrinkage.
    z=(test-test.mean(0))/np.maximum(test.std(0),EPS)
    p=LedoitWolf().fit(z).precision_
    pc=np.abs(p/np.sqrt(np.outer(np.diag(p),np.diag(p))))
    return dict(spearman=sp,partial_ledoit_wolf=pc,plv=plv_matrix(test))

def main():
    p=argparse.ArgumentParser();p.add_argument('--data',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--networks',nargs='+',choices=['R11','R12','R13','R14'],required=True);args=p.parse_args()
    args.out.mkdir(exist_ok=False,parents=True)
    meta={'commit':subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),'python':platform.python_version(),'numpy':np.__version__,'inputs':{},'networks':args.networks,'indices':INDICES,'ridges':RIDGES,'mapping':'identity assumed; source ordering not explicitly verified'}
    rows=[]; diagnostics=[]; verification=[]
    for network in args.networks:
        f=unique(args.data/'structure',f'Net_{network[1:]}.dat'); meta['inputs'][str(f)]=digest(f)
        truth,_=decode_topology(np.loadtxt(f));_,cand=local_candidates(truth); eligible={e:v for e,v in cand.items() if v}; tri=np.triu_indices(28,1)
        for index in INDICES:
            records=[]
            for rep in (1,3):
                f=unique(args.data/network,f'ST_{index}_{rep}.dat');meta['inputs'][str(f)]=digest(f); records.append(load(f))
            train,test=records; a,b,c,d=design(train,test);g=a.T@a/len(a);h=a.T@b/len(a)
            eig=np.linalg.eigvalsh(g); s=np.linalg.svd(a,compute_uv=False)
            methods=prediction_scores(train,test);methods.pop('conditional');methods.update(controls(test))
            for ridge in RIDGES:
                name=f'ridge_{ridge:g}'
                methods[name]=zero_scores(a,b,c,d) if ridge==0 else conditional_variant(train,test,2,ridge)
                w=svd_fit(a,b,ridge) if ridge==0 else np.linalg.solve(g+ridge*np.eye(len(g)),h)
                mse=np.mean((d-c@w)**2,axis=0)
                diagnostics.append(dict(network=network,index=index,ridge=ridge,eigen_min=float(eig[0]),eigen_max=float(eig[-1]),condition=float((eig[-1]+ridge)/(eig[0]+ridge)),effective_rank=int(np.sum(s>s[0]*1e-12)),coefficient_norm=float(np.linalg.norm(w)),full_test_mse=float(mse.mean()),degrees_freedom=float(np.sum(s*s/(s*s+len(a)*ridge)))))
                if index==0:
                    independent=svd_fit(a,b,ridge)
                    gram=np.mean(d*d,axis=0)-2*np.sum(w*(c.T@d/len(c)),axis=0)+np.sum(w*((c.T@c/len(c))@w),axis=0)
                    verification.append(dict(network=network,ridge=ridge,svd_max_prediction_difference=float(np.max(np.abs(c@w-c@independent))),gram_mse_max_difference=float(np.max(np.abs(gram-mse)))))
            for name,m in methods.items():
                ds=[local_rank(m,e,v) for e,v in eligible.items()]
                row=dict(network=network,index=index,method=name,local_D=float(np.mean(ds)),**ranking_metrics(truth[tri],m[tri])); rows.append(row);append_rows(args.out/'metrics.csv',[row])
            if index==20:
                rng=np.random.default_rng(20261203); matrix=methods['ridge_0.01']; null=[]
                for _ in range(100):
                    perm=rng.permutation(28);m=matrix[np.ix_(perm,perm)];null.append(float(np.mean([local_rank(m,e,v) for e,v in eligible.items()])))
                (args.out/f'{network}-label-permutations.json').write_text(json.dumps(null,indent=2)+'\n')
            (args.out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
            print(network,index,flush=True)
    contrasts=[]
    for n in args.networks:
        for method in sorted({r['method'] for r in rows}):
            dd={r['index']:r['local_D'] for r in rows if r['network']==n and r['method']==method}
            weak=np.mean([dd[i] for i in (3,5,7)]); middle=np.mean([dd[i] for i in (15,20,25)]);strong=np.mean([dd[i] for i in (90,95,100)])
            contrasts.append(dict(network=n,method=method,weak=float(weak),middle=float(middle),strong=float(strong),weak_minus_middle=float(weak-middle),strong_minus_middle=float(strong-middle),passed=bool(weak>middle and strong>middle)))
    assoc=[]
    for n in args.networks:
        for ridge in RIDGES:
            dg=[r for r in diagnostics if r['network']==n and r['ridge']==ridge]
            dr=[next(r['local_D'] for r in rows if r['network']==n and r['index']==v['index'] and r['method']==f'ridge_{ridge:g}') for v in dg]
            assoc.append(dict(network=n,ridge=ridge,spearman_condition_D=float(spearmanr([np.log10(v['condition']) for v in dg],dr).statistic)))
    for name,value in [('diagnostics',diagnostics),('numerical-verification',verification),('contrasts',contrasts),('conditioning-association',assoc)]:
        (args.out/f'{name}.json').write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':main()
