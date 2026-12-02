"""Exploratory IPD-06 on previously studied networks R1-R6."""
import argparse
import json
import subprocess
from pathlib import Path
import numpy as np
import scipy
from scipy.sparse.csgraph import shortest_path
from scipy.stats import spearmanr
import sklearn
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .topology import INDICES, decode_topology, prediction_scores, ranking_metrics, unique
from .local_geometry import local_candidates, local_rank, plv_matrix
from .window import phase_coherence, write_csv
from .evaluate import load
from .inspect_data import digest

def geometry(a,i,j):
    b=a.copy()
    b[i,j]=b[j,i]=0
    d=shortest_path(b,directed=False,unweighted=True,indices=i)[j]
    common=int(np.dot(a[i],a[j]))
    # Simple length-three paths in graph with focal edge removed.
    four=int(sum(b[i,u]*b[u,v]*b[v,j]
                 for u in range(len(b)) for v in range(len(b))
                 if len({i,j,u,v})==4))
    return dict(common_neighbors=common,four_cycles=four,
                alternative_length=int(d) if np.isfinite(d) else len(a),
                bridge=int(not np.isfinite(d)))

def rho(a,b):
    if len(a)<2 or np.ptp(a)==0 or np.ptp(b)==0:
        return None
    return float(spearmanr(a,b).statistic)

def features(rows,extended):
    keys=("common_neighbors","four_cycles","alternative_length","bridge","competitors")
    return np.array([[float(r["index"]==i) for i in INDICES[1:]]
                     +[r["plv"]]+([r[k] for k in keys] if extended else []) for r in rows])

def cross_validate(rows):
    rows=[r for r in rows if r["index"]!=0 and r["method"]=="conditional"]
    folds=[]; predictions=[]
    for n in sorted({r["network"] for r in rows}):
        tr=[r for r in rows if r["network"]!=n]
        te=[r for r in rows if r["network"]==n]
        y=np.array([r["D"] for r in te])
        result=dict(network=n,n=len(te))
        ps={}
        for name,ext in (("baseline",False),("geometry",True)):
            model=make_pipeline(StandardScaler(),Ridge(alpha=1))
            model.fit(features(tr,ext),[r["D"] for r in tr])
            pred=np.clip(model.predict(features(te,ext)),0,1)
            ps[name]=pred
            result[name+"_mae"]=float(np.mean(np.abs(pred-y)))
        result["mae_improvement"]=result["baseline_mae"]-result["geometry_mae"]
        folds.append(result)
        for k,r in enumerate(te):
            predictions.append(dict(network=n,index=r["index"],node_i=r["node_i"],node_j=r["node_j"],
                                    D=r["D"],baseline=float(ps["baseline"][k]),geometry=float(ps["geometry"][k])))
    return folds,predictions

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--structure",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.out.exists() and any(a.out.iterdir()):
        raise SystemExit("Output not empty")
    a.out.mkdir(parents=True,exist_ok=True)
    rows=[]; metrics=[]; assoc=[]; hashes={}
    for number in range(1,7):
        n=f"R{number}"
        f=unique(a.structure,f"Net_{number}.dat")
        truth,encoding=decode_topology(np.loadtxt(f))
        if truth.sum()!=84 or np.any(truth.sum(axis=1)==0):
            raise ValueError(f"{n}: expected 42 edges, no isolated nodes")
        hashes["structure/"+f.name]=digest(f)
        tri=np.triu_indices(28,1)
        _,cand=local_candidates(truth)
        eligible={e:v for e,v in cand.items() if v}
        if not eligible:
            raise ValueError("No eligible edges")
        geom={e:geometry(truth,*e) for e in eligible}
        for index in INDICES:
            records=[]
            for repeat in (1,3):
                f=unique(a.data/n,f"ST_{index}_{repeat}.dat")
                hashes[n+"/"+str(f.relative_to(a.data/n))]=digest(f)
                records.append(load(f))
            train,test=records
            methods=prediction_scores(train,test)
            plv=plv_matrix(test)
            phase=phase_coherence(test)
            for method,matrix in methods.items():
                group=[]
                for (i,j),neg in eligible.items():
                    row=dict(network=n,index=index,method=method,node_i=int(i+1),node_j=int(j+1),
                             competitors=len(neg),D=local_rank(matrix,(i,j),neg),
                             plv=float(plv[i,j]),**geom[(i,j)])
                    group.append(row);rows.append(row)
                metrics.append(dict(network=n,index=index,method=method,eligible_edges=len(group),
                                    local_D=float(np.mean([r["D"] for r in group])),
                                    global_phase=phase,edge_plv=float(np.mean([r["plv"] for r in group])),
                                    **ranking_metrics(truth[tri],matrix[tri])))
                for key in ("plv","common_neighbors","four_cycles","alternative_length","bridge","competitors"):
                    assoc.append(dict(network=n,index=index,method=method,feature=key,
                                      rho=rho([r["D"] for r in group],[r[key] for r in group])))
            print(n,index,flush=True)
    folds,predictions=cross_validate(rows)
    for name,data in (("local_edges.csv",rows),("metrics.csv",metrics),("associations.csv",assoc),
                      ("folds.csv",folds),("held_network_predictions.csv",predictions)):
        write_csv(a.out/name,data)
    fig,ax=plt.subplots(figsize=(9,5))
    for n in sorted({m["network"] for m in metrics}):
        g=[m for m in metrics if m["network"]==n and m["method"]=="conditional"]
        ax.plot([m["index"]/100 for m in g],[m["local_D"] for m in g],"o-",label=n)
    ax.set(xlabel="Nominal coupling index / 100",ylabel="Local D",ylim=(0,1))
    ax.legend();fig.tight_layout();fig.savefig(a.out/"local-D.png",dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4))
    ax.bar([f["network"] for f in folds],[f["mae_improvement"] for f in folds])
    ax.axhline(0,color="black",linewidth=1)
    ax.set(ylabel="Baseline MAE minus geometry MAE",title="Exploratory held-network comparison")
    fig.tight_layout();fig.savefig(a.out/"geometry-mae.png",dpi=150);plt.close(fig)
    meta=dict(stage="exploratory",dataset="10.5281/zenodo.3521009",networks=[f"R{i}" for i in range(1,7)],
              indices=INDICES,train_repeat=1,test_repeat=3,lag=2,ridge=.01,phase_trim=500,
              mapping_note="Assumed identity mapping; not independently verified",
              git_commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
              numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,
              matplotlib=matplotlib.__version__,sha256=hashes,folds=folds,
              mean_mae_improvement=float(np.mean([f["mae_improvement"] for f in folds])),
              caveat="Known topology features; dependent edges; previously studied networks; no confirmatory claim.")
    (a.out/"run.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"folds":folds,"mean_mae_improvement":meta["mean_mae_improvement"]},indent=2))

if __name__=="__main__":
    main()
