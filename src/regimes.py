"""IPD-07: fixed observability contrasts on new configurations."""
import argparse
import json
import subprocess
from pathlib import Path
import numpy as np
import scipy
import sklearn
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .topology import INDICES, RIDGE, decode_topology, prediction_scores, ranking_metrics, unique
from .local_geometry import local_candidates, local_rank, plv_matrix
from .window import phase_coherence, write_csv
from .evaluate import load
from .inspect_data import digest

NETWORKS = ("R7", "R8", "R9", "R10")
REPEATS = (3, 2)

def contrasts(d):
    low = float(d[5] - d[20])
    high = float(d[100] - d[20])
    if not np.isfinite([low, high]).all():
        raise ValueError("Nonfinite contrast")
    return dict(D5=float(d[5]), D20=float(d[20]), D100=float(d[100]),
                weak_minus_middle=low, strong_minus_middle=high,
                weak_above_middle=low > 0, strong_above_middle=high > 0,
                passed=low > 0 and high > 0)

def joint_decision(decisions):
    if set(decisions) != set(NETWORKS):
        raise ValueError("All four networks required")
    return dict(passed=all(decisions[n]["passed"] for n in NETWORKS),
                contrasts_passed=sum(int(decisions[n][k]) for n in NETWORKS
                                     for k in ("weak_above_middle","strong_above_middle")),
                networks=decisions)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--structure",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.out.exists() and any(a.out.iterdir()):
        raise SystemExit("Output not empty")
    a.out.mkdir(parents=True,exist_ok=True)
    hashes={}; pairs=[]; local=[]; metrics=[]; coverage={}
    for n in NETWORKS:
        f=unique(a.structure,f"Net_{n[1:]}.dat")
        truth,encoding=decode_topology(np.loadtxt(f))
        if truth.sum()!=84 or np.any(truth.sum(axis=1)==0):
            raise ValueError(f"{n}: expected 42 edges and 28 nonisolated nodes")
        hashes["structure/"+f.name]=digest(f)
        tri=np.triu_indices(28,1)
        y=truth[tri]
        dist,cand=local_candidates(truth)
        eligible={e:v for e,v in cand.items() if v}
        if not eligible:
            raise ValueError(f"{n}: no eligible edges")
        coverage[n]=dict(physical_edges=int(y.sum()),eligible_edges=len(eligible),encoding=encoding)
        for index in INDICES:
            records={}
            for rep in (1,2,3):
                f=unique(a.data/n,f"ST_{index}_{rep}.dat")
                hashes[n+"/"+str(f.relative_to(a.data/n))]=digest(f)
                records[rep]=load(f)
            for rep in REPEATS:
                test=records[rep]
                methods=prediction_scores(records[1],test)
                plv=plv_matrix(test)
                phase=phase_coherence(test)
                for method,matrix in methods.items():
                    ds=[local_rank(matrix,e,v) for e,v in eligible.items()]
                    metrics.append(dict(network=n,index=index,test_repeat=rep,method=method,
                                        local_D=float(np.mean(ds)),global_phase=phase,
                                        edge_plv=float(np.mean([plv[e] for e in eligible])),
                                        eligible_edges=len(eligible),**ranking_metrics(y,matrix[tri])))
                    for (i,j),neg in cand.items():
                        local.append(dict(network=n,index=index,test_repeat=rep,method=method,
                                          node_i=int(i+1),node_j=int(j+1),competitors=len(neg),
                                          D=local_rank(matrix,(i,j),neg),plv=float(plv[i,j])))
                    for i,j in zip(*tri):
                        pairs.append(dict(network=n,index=index,test_repeat=rep,method=method,
                                          node_i=int(i+1),node_j=int(j+1),physical_edge=int(truth[i,j]),
                                          distance=int(dist[i,j]) if np.isfinite(dist[i,j]) else -1,
                                          score=float(matrix[i,j]),plv=float(plv[i,j])))
                print(n,index,"test repeat",rep,flush=True)
    decisions={}
    for rep in REPEATS:
        dd={}
        for n in NETWORKS:
            g={m["index"]:m["local_D"] for m in metrics
               if m["network"]==n and m["test_repeat"]==rep and m["method"]=="conditional"}
            dd[n]=contrasts(g)
        decisions[str(rep)]=joint_decision(dd)
    for name,data in (("pairs.csv",pairs),("local_edges.csv",local),("metrics.csv",metrics)):
        write_csv(a.out/name,data)
    for rep in REPEATS:
        fig,ax=plt.subplots(figsize=(8,4))
        for n in NETWORKS:
            g=[m for m in metrics if m["network"]==n and m["test_repeat"]==rep and m["method"]=="conditional"]
            ax.plot([m["index"]/100 for m in g],[m["local_D"] for m in g],"o-",label=n)
        ax.axhline(.5,linestyle=":",label="equal-ranking reference")
        ax.axvline(.2,linestyle="--",label="prespecified middle index")
        ax.set(xlabel="Nominal coupling index / 100",ylabel="Local D",ylim=(0,1.02))
        ax.legend();fig.tight_layout();fig.savefig(a.out/f"regimes-repeat-{rep}.png",dpi=150);plt.close(fig)
    meta=dict(dataset="10.5281/zenodo.3521009",networks=NETWORKS,indices=INDICES,
              train_repeat=1,primary_test_repeat=3,sensitivity_test_repeat=2,lag=2,ridge=RIDGE,phase_trim=500,
              mapping_note="Assumed identity mapping; not independently verified",coverage=coverage,
              git_commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
              numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,
              matplotlib=matplotlib.__version__,sha256=hashes,metrics=metrics,
              primary=decisions["3"],sensitivity=decisions["2"],
              caveat="Same apparatus; dependent edges; shared training repeat; no causal or onset claim.")
    (a.out/"run.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"primary":meta["primary"],"sensitivity":meta["sensitivity"]},indent=2))

if __name__=="__main__":
    main()
