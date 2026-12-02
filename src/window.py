"""IPD-04: prespecified distinguishability window and phase coherence."""
import argparse
import csv
import json
import subprocess
from pathlib import Path
import numpy as np
import scipy
from scipy.signal import hilbert
from scipy.stats import spearmanr
import sklearn
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .topology import INDICES, RIDGE, decode_topology, prediction_scores, ranking_metrics, unique
from .evaluate import load
from .inspect_data import digest

def phase_coherence(x, trim=500):
    x=np.asarray(x,dtype=float)
    if x.ndim!=2 or len(x)<=2*trim or trim<0 or not np.isfinite(x).all():
        raise ValueError("Invalid phase-coherence input")
    centered=x-x.mean(axis=0)
    if np.any(np.std(centered,axis=0)<1e-12):
        raise ValueError("Constant channel; phase is undefined")
    u=np.exp(1j*np.angle(hilbert(centered,axis=0)))
    if trim:
        u=u[trim:-trim]
    return float(np.mean(np.abs(u.mean(axis=1))))

def criteria(ap, coherence):
    weak=(ap[5]+ap[10])/2
    strong=(ap[50]+ap[100])/2
    s_weak=(coherence[5]+coherence[10])/2
    s_strong=(coherence[50]+coherence[100])/2
    checks={"weak_above_zero":bool(weak>ap[0]),"weak_above_strong":bool(weak>strong),
            "strong_more_coherent":bool(s_strong>s_weak)}
    return dict(ap_weak=float(weak),ap_strong=float(strong),ap_zero=float(ap[0]),
                coherence_weak=float(s_weak),coherence_strong=float(s_strong),
                checks=checks,passed=all(checks.values()))

def write_csv(path,rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--structure",type=Path,required=True)
    p.add_argument("--network",choices=["R3","R4"],required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mapping-note",required=True)
    a=p.parse_args()
    if not a.mapping_note.strip():
        p.error("Mapping note required")
    if a.out.exists() and any(a.out.iterdir()):
        raise SystemExit("Output not empty")
    a.out.mkdir(parents=True,exist_ok=True)
    f=unique(a.structure,"Net_"+a.network[1:]+".dat")
    truth,encoding=decode_topology(np.loadtxt(f))
    if truth.sum()!=84 or np.any(truth.sum(axis=1)==0):
        raise ValueError("Expected 42 undirected edges and 28 nonisolated nodes")
    tri=np.triu_indices(28,1)
    y=truth[tri]
    hashes={"structure/"+f.name:digest(f)}
    rows=[]; metrics=[]; sync=[]
    for index in INDICES:
        records=[]
        for repeat in (1,3):
            f=unique(a.data,f"ST_{index}_{repeat}.dat")
            hashes[str(f.relative_to(a.data))]=digest(f)
            records.append(load(f))
        train,test=records
        methods=prediction_scores(train,test)
        s=phase_coherence(test)
        sync.append(dict(index=index,kappa=index/100,phase_coherence=s,
                         mean_abs_correlation=float(methods["correlation"][tri].mean())))
        for method,matrix in methods.items():
            v=matrix[tri]
            metrics.append(dict(index=index,kappa=index/100,method=method,**ranking_metrics(y,v)))
            for i,j,label,score in zip(*tri,y,v):
                rows.append(dict(index=index,method=method,node_i=int(i+1),node_j=int(j+1),
                                 physical_edge=int(label),score=float(score)))
        print(f"{a.network} index={index} phase_coherence={s:.6f}",flush=True)
    ap={m["index"]:m["ap"] for m in metrics if m["method"]=="conditional"}
    coherence={m["index"]:m["phase_coherence"] for m in sync}
    decision=criteria(ap,coherence)
    xx=[i for i in INDICES if i]
    av=[ap[i] for i in xx]; sv=[coherence[i] for i in xx]
    rho=float(spearmanr(av,sv).statistic) if np.ptp(av)>0 and np.ptp(sv)>0 else None
    for name,data in [("edges.csv",rows),("metrics.csv",metrics),("synchronization.csv",sync)]:
        write_csv(a.out/name,data)
    fig,ax=plt.subplots(figsize=(8,4))
    for method in ("correlation","pairwise","conditional"):
        g=[m for m in metrics if m["method"]==method]
        ax.plot([m["kappa"] for m in g],[m["ap"] for m in g],"o-",label=method)
    ax.axhline(float(y.mean()),linestyle=":",label="edge prevalence")
    ax.axvspan(.05,.10,alpha=.12,label="prespecified weak region")
    ax.set(xlabel="Nominal coupling index / 100",ylabel="Average precision",ylim=(0,1.02))
    ax.legend();fig.tight_layout();fig.savefig(a.out/"distinguishability.png",dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4))
    for key in ("phase_coherence","mean_abs_correlation"):
        ax.plot([m["kappa"] for m in sync],[m[key] for m in sync],"o-",label=key)
    ax.set(xlabel="Nominal coupling index / 100",ylabel="Synchronization proxy",ylim=(0,1.02))
    ax.legend();fig.tight_layout();fig.savefig(a.out/"synchronization.png",dpi=150);plt.close(fig)
    meta=dict(dataset="10.5281/zenodo.3521009",network=a.network,indices=INDICES,
              topology_encoding=encoding,mapping_note=a.mapping_note,train_repeat=1,test_repeat=3,
              lag=2,ridge=RIDGE,phase_trim=500,physical_edges=int(y.sum()),candidate_pairs=len(y),
              git_commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
              numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,
              matplotlib=matplotlib.__version__,sha256=hashes,metrics=metrics,
              synchronization=sync,decision=decision,spearman_nonzero_descriptive=rho,
              caveat="Phase proxy; same apparatus; mapping assumed; no causal mechanism.")
    (a.out/"run.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(json.dumps(decision,indent=2))

if __name__=="__main__":
    main()
