"""IPD-05: local edge distinguishability against distance-two alternatives."""
import argparse
import json
import subprocess
from pathlib import Path
import numpy as np
import scipy
from scipy.signal import hilbert
from scipy.sparse.csgraph import shortest_path
from scipy.stats import spearmanr
import sklearn
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .topology import INDICES, RIDGE, decode_topology, prediction_scores, ranking_metrics, unique
from .evaluate import load
from .inspect_data import digest
from .window import criteria, write_csv

def plv_matrix(x, trim=500):
    x=np.asarray(x,dtype=float)
    if x.ndim!=2 or len(x)<=2*trim or trim<0 or not np.isfinite(x).all():
        raise ValueError("Invalid phase input")
    centered=x-x.mean(axis=0)
    if np.any(np.std(centered,axis=0)<1e-12):
        raise ValueError("Constant channel; phase undefined")
    u=np.exp(1j*np.angle(hilbert(centered,axis=0)))
    if trim:
        u=u[trim:-trim]
    return np.abs(u.conj().T@u/len(u))

def local_candidates(truth):
    dist=shortest_path(truth,directed=False,unweighted=True)
    tri=np.triu_indices(len(truth),1)
    pairs=list(zip(*tri))
    negatives=[(i,j) for i,j in pairs if dist[i,j]==2]
    candidates={}
    for i,j in pairs:
        if truth[i,j]:
            candidates[(i,j)]=[(a,b) for a,b in negatives if i in (a,b) or j in (a,b)]
    return dist,candidates

def local_rank(matrix, edge, negatives):
    if not negatives:
        return None
    v=matrix[edge]
    x=np.array([matrix[p] for p in negatives])
    return float(np.mean((v>x)+.5*(v==x)))

def rho_or_none(a,b):
    if len(a)<2 or np.ptp(a)==0 or np.ptp(b)==0:
        return None
    return float(spearmanr(a,b).statistic)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--structure",type=Path,required=True)
    p.add_argument("--network",choices=["R5","R6"],required=True)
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
    dist,candidates=local_candidates(truth)
    eligible={e:neg for e,neg in candidates.items() if neg}
    if not eligible:
        raise ValueError("No eligible local edge comparisons")
    hashes={"structure/"+f.name:digest(f)}
    pairs=[]; local=[]; metrics=[]; distance_rows=[]
    for index in INDICES:
        records=[]
        for repeat in (1,3):
            f=unique(a.data,f"ST_{index}_{repeat}.dat")
            hashes[str(f.relative_to(a.data))]=digest(f)
            records.append(load(f))
        train,test=records
        methods=prediction_scores(train,test)
        plv=plv_matrix(test)
        for method,matrix in methods.items():
            ds=[local_rank(matrix,e,neg) for e,neg in eligible.items()]
            ps=[float(plv[e]) for e in eligible]
            metrics.append(dict(index=index,kappa=index/100,method=method,
                                local_D=float(np.mean(ds)),mean_edge_plv=float(np.mean(ps)),
                                rho_D_plv=rho_or_none(ds,ps),**ranking_metrics(y,matrix[tri])))
            for e,neg in candidates.items():
                i,j=e
                local.append(dict(index=index,method=method,node_i=int(i+1),node_j=int(j+1),
                                  negatives=len(neg),D=local_rank(matrix,e,neg),plv=float(plv[e])))
            for i,j in zip(*tri):
                pairs.append(dict(index=index,method=method,node_i=int(i+1),node_j=int(j+1),
                                  physical_edge=int(truth[i,j]),distance=int(dist[i,j]) if np.isfinite(dist[i,j]) else -1,
                                  score=float(matrix[i,j]),plv=float(plv[i,j])))
            dv=dist[tri]
            for d in sorted(set(dv.tolist())):
                sel=dv==d
                distance_rows.append(dict(index=index,method=method,distance=int(d) if np.isfinite(d) else -1,
                                          count=int(sel.sum()),mean_score=float(matrix[tri][sel].mean()),
                                          mean_plv=float(plv[tri][sel].mean())))
        print(f"{a.network} index={index} local conditional D={metrics[-1]['local_D']:.6f}",flush=True)
    cm={m["index"]:m for m in metrics if m["method"]=="conditional"}
    decision=criteria({i:m["local_D"] for i,m in cm.items()},{i:m["mean_edge_plv"] for i,m in cm.items()})
    decision={k.replace("ap_","D_").replace("coherence_","plv_"):v for k,v in decision.items()}
    for name,data in [("pairs.csv",pairs),("local_edges.csv",local),("metrics.csv",metrics),("distance_summary.csv",distance_rows)]:
        write_csv(a.out/name,data)
    fig,ax=plt.subplots(figsize=(8,4))
    for method in ("correlation","pairwise","conditional"):
        g=[m for m in metrics if m["method"]==method]
        ax.plot([m["kappa"] for m in g],[m["local_D"] for m in g],"o-",label=method)
    ax.axhline(.5,linestyle=":",label="equal-ranking reference")
    ax.axvspan(.05,.10,alpha=.12)
    ax.set(xlabel="Nominal coupling index / 100",ylabel="Local distinguishability D",ylim=(0,1.02))
    ax.legend();fig.tight_layout();fig.savefig(a.out/"local-distinguishability.png",dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4))
    ax.plot([i/100 for i in INDICES],[cm[i]["mean_edge_plv"] for i in INDICES],"o-")
    ax.set(xlabel="Nominal coupling index / 100",ylabel="Mean eligible-edge PLV",ylim=(0,1.02))
    fig.tight_layout();fig.savefig(a.out/"edge-phase-locking.png",dpi=150);plt.close(fig)
    meta=dict(dataset="10.5281/zenodo.3521009",network=a.network,indices=INDICES,
              topology_encoding=encoding,mapping_note=a.mapping_note,train_repeat=1,test_repeat=3,
              lag=2,ridge=RIDGE,phase_trim=500,physical_edges=int(y.sum()),candidate_pairs=len(y),
              eligible_edges=len(eligible),git_commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
              numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,
              matplotlib=matplotlib.__version__,sha256=hashes,metrics=metrics,decision=decision,
              caveat="Label-dependent local diagnostic; assumed mapping; phase proxy; no causal claim.")
    (a.out/"run.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(json.dumps(decision,indent=2))

if __name__=="__main__":
    main()
