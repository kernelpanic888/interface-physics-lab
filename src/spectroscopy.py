"""IPD-08: dense coupling sweep and fixed estimator sensitivity."""
import argparse
import csv
import json
import subprocess
from pathlib import Path
import numpy as np
import scipy
import sklearn
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .baseline import lagged
from .topology import EPS, decode_topology, prediction_scores, ranking_metrics, unique
from .local_geometry import local_candidates, local_rank, plv_matrix
from .window import phase_coherence, write_csv
from .evaluate import load
from .inspect_data import digest

NETWORKS=("R11","R12")
INDICES=tuple(range(101))
VARIANTS={"conditional_lag1":(1,.01),"conditional_lag4":(4,.01),"conditional_ridge001":(2,.001)}
METHODS=("conditional",*VARIANTS,"pairwise","correlation")
BANDS={"weak":tuple(range(3,8)),"middle":tuple(range(15,26)),"strong":tuple(range(90,101))}

def conditional_variant(train,test,lag,ridge):
    """Same sufficient-statistic estimator as IPD-03, parameterized."""
    n=train.shape[1]
    mu=train.mean(axis=0)
    scale=np.maximum(train.std(axis=0),EPS)
    a,b=lagged((train-mu)/scale,lag)
    c,d=lagged((test-mu)/scale,lag)
    a,c=a.reshape(len(a),-1),c.reshape(len(c),-1)
    am,bm=a.mean(axis=0),b.mean(axis=0)
    a,b=a-am,b-bm
    c,d=c-am,d-bm
    g=a.T@a/len(a); h=a.T@b/len(a)
    gt=c.T@c/len(c); ht=c.T@d/len(c)
    yy=np.mean(d*d,axis=0)
    def mse(cols):
        w=np.linalg.solve(g[np.ix_(cols,cols)]+ridge*np.eye(len(cols)),h[cols,:])
        cross=np.sum(w*ht[cols,:],axis=0)
        quad=np.sum(w*(gt[np.ix_(cols,cols)]@w),axis=0)
        return np.maximum(yy-2*cross+quad,EPS)
    cols=np.arange(lag*n)
    full=mse(cols)
    q=np.zeros((n,n))
    for j in range(n):
        q[:,j]=np.log(mse(cols[cols//lag!=j])/full)
    q=(q+q.T)/2
    np.fill_diagonal(q,0)
    return q

def band_decision(d):
    if set(d)!=set(INDICES) or not np.isfinite(list(d.values())).all():
        raise ValueError("Full finite grid required")
    avg={k:float(np.mean([d[i] for i in v])) for k,v in BANDS.items()}
    w=avg["weak"]-avg["middle"]; s=avg["strong"]-avg["middle"]
    minimum=min(d[i] for i in range(10,41))
    return dict(**avg,weak_minus_middle=w,strong_minus_middle=s,
                weak_above_middle=w>0,strong_above_middle=s>0,passed=w>0 and s>0,
                anchor_weak_minus_middle=float(d[5]-d[20]),anchor_strong_minus_middle=float(d[100]-d[20]),
                descriptive_min_D=float(minimum),descriptive_min_indices=[i for i in range(10,41) if d[i]==minimum])

def append_rows(path,rows):
    with path.open("a",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        if f.tell()==0:
            writer.writeheader()
        writer.writerows(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--structure",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.out.exists() and any(a.out.iterdir()):
        raise SystemExit("Output not empty")
    a.out.mkdir(parents=True,exist_ok=True)
    hashes={}; metrics=[]; coverage={}
    for n in NETWORKS:
        f=unique(a.structure,f"Net_{n[1:]}.dat")
        truth,encoding=decode_topology(np.loadtxt(f))
        if truth.sum()!=84 or np.any(truth.sum(axis=1)==0):
            raise ValueError(f"{n}: expected 42 edges and 28 nonisolated nodes")
        hashes["structure/"+f.name]=digest(f)
        tri=np.triu_indices(28,1); y=truth[tri]
        dist,cand=local_candidates(truth)
        eligible={e:v for e,v in cand.items() if v}
        if not eligible:
            raise ValueError(f"{n}: no eligible edges")
        coverage[n]=dict(physical_edges=int(y.sum()),eligible_edges=len(eligible),encoding=encoding)
        for index in INDICES:
            records=[]
            for rep in (1,3):
                f=unique(a.data/n,f"ST_{index}_{rep}.dat")
                hashes[n+"/"+str(f.relative_to(a.data/n))]=digest(f)
                records.append(load(f))
            train,test=records
            methods=prediction_scores(train,test)
            for name,(lag,ridge) in VARIANTS.items():
                methods[name]=conditional_variant(train,test,lag,ridge)
            plv=plv_matrix(test); phase=phase_coherence(test)
            group=[]; pairs=[]; local=[]
            for method in METHODS:
                matrix=methods[method]
                ds=[local_rank(matrix,e,v) for e,v in eligible.items()]
                group.append(dict(network=n,index=index,method=method,
                                  local_D=float(np.mean(ds)),global_phase=phase,
                                  edge_plv=float(np.mean([plv[e] for e in eligible])),
                                  eligible_edges=len(eligible),**ranking_metrics(y,matrix[tri])))
                for (i,j),neg in cand.items():
                    local.append(dict(network=n,index=index,method=method,node_i=int(i+1),node_j=int(j+1),
                                      competitors=len(neg),D=local_rank(matrix,(i,j),neg),plv=float(plv[i,j])))
                for i,j in zip(*tri):
                    pairs.append(dict(network=n,index=index,method=method,node_i=int(i+1),node_j=int(j+1),
                                      physical_edge=int(truth[i,j]),distance=int(dist[i,j]) if np.isfinite(dist[i,j]) else -1,
                                      score=float(matrix[i,j]),plv=float(plv[i,j])))
            for name,rows in (("metrics.csv",group),("pairs.csv",pairs),("local_edges.csv",local)):
                append_rows(a.out/name,rows)
            metrics.extend(group)
            (a.out/"input-hashes.json").write_text(json.dumps(hashes,indent=2)+"\n")
            print(n,index,"/100",flush=True)
    decisions={}
    flat=[]
    for method in METHODS:
        dd={}
        for n in NETWORKS:
            d={m["index"]:m["local_D"] for m in metrics if m["network"]==n and m["method"]==method}
            dd[n]=band_decision(d)
            flat.append(dict(network=n,method=method,**dd[n]))
        decisions[method]=dict(networks=dd,passed=all(v["passed"] for v in dd.values()),
                               contrasts_passed=sum(int(v[k]) for v in dd.values() for k in ("weak_above_middle","strong_above_middle")))
    write_csv(a.out/"contrasts.csv",flat)
    for n in NETWORKS:
        fig,ax=plt.subplots(figsize=(11,5))
        for method in METHODS:
            g=[m for m in metrics if m["network"]==n and m["method"]==method]
            ax.plot([m["index"]/100 for m in g],[m["local_D"] for m in g],label=method,linewidth=1.2)
        for band in BANDS.values():
            ax.axvspan(band[0]/100,band[-1]/100,alpha=.09)
        ax.axhline(.5,linestyle=":",label="equal-ranking reference")
        ax.set(xlabel="Nominal coupling index / 100",ylabel="Local D",ylim=(0,1.02),title=n+" | unsmoothed spectrum")
        ax.legend(ncol=2);fig.tight_layout();fig.savefig(a.out/f"{n}-spectrum.png",dpi=150);plt.close(fig)
        g=[m for m in metrics if m["network"]==n and m["method"]=="conditional"]
        fig,ax=plt.subplots(figsize=(11,5))
        for key in ("local_D","edge_plv","global_phase"):
            ax.plot([m["index"]/100 for m in g],[m[key] for m in g],label=key)
        ax.set(xlabel="Nominal coupling index / 100",ylim=(0,1.02),title=n+" | canonical and phase proxies")
        ax.legend();fig.tight_layout();fig.savefig(a.out/f"{n}-phase.png",dpi=150);plt.close(fig)
    meta=dict(dataset="10.5281/zenodo.3521009",networks=NETWORKS,indices=INDICES,bands=BANDS,
              train_repeat=1,test_repeat=3,canonical_lag=2,canonical_ridge=.01,variants=VARIANTS,phase_trim=500,
              coverage=coverage,mapping_note="Assumed identity mapping; not independently verified",
              git_commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
              numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,
              matplotlib=matplotlib.__version__,sha256=hashes,decisions=decisions,
              primary_pass=decisions["conditional"]["passed"],
              conditional_family_pass=all(decisions[m]["passed"] for m in ("conditional",*VARIANTS)),
              all_methods_pass=all(decisions[m]["passed"] for m in METHODS),
              caveat="Known topology evaluation; same apparatus; dependent edges; no causal or universal claim.")
    (a.out/"run.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:meta[k] for k in ("primary_pass","conditional_family_pass","all_methods_pass","decisions")},indent=2))

if __name__=="__main__":
    main()
