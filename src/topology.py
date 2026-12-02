"""Fixed split, undirected topology ranking from observed scalar voltages."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .baseline import lagged
from .evaluate import load
from .inspect_data import digest

INDICES = (0, 5, 10, 20, 50, 100)
RIDGE = .01
EPS = 1e-12

def validate_adjacency(a, n=28):
    a = np.asarray(a)
    if a.shape != (n,n) or not np.isin(a,[0,1]).all():
        raise ValueError(f"Expected binary {n}x{n} adjacency matrix; got {a.shape}")
    if not np.array_equal(a,a.T) or np.any(np.diag(a)):
        raise ValueError("Expected symmetric adjacency with zero diagonal")
    y=a[np.triu_indices(n,1)]
    if len(np.unique(y))!=2:
        raise ValueError("Both edge and nonedge classes required")
    return a.astype(int)

def decode_topology(raw, n=28):
    """Decode a symmetric matrix or a complete-coverage undirected edge list.

    The base is inferred only from the actual node labels, never from prediction
    scores. Return the adjacency and input encoding metadata.
    """
    raw = np.asarray(raw)
    if raw.shape == (n, n):
        return validate_adjacency(raw, n), {"format": "adjacency_matrix", "node_id_base": None}
    if raw.ndim != 2 or raw.shape[1] != 2 or len(raw) == 0:
        raise ValueError(f"Expected {n}x{n} matrix or two-column edge list; got {raw.shape}")
    if not np.isfinite(raw).all() or not np.equal(raw, np.floor(raw)).all():
        raise ValueError("Edge list must contain finite integer node labels")
    labels = set(raw.ravel().tolist())
    if labels == set(range(n)):
        base = 0
    elif labels == set(range(1, n+1)):
        base = 1
    else:
        raise ValueError("Cannot establish a complete 0-based or 1-based node range; inspect source labels")
    edges = raw.astype(int) - base
    if np.any(edges[:, 0] == edges[:, 1]):
        raise ValueError("Self-loop in undirected physical edge list")
    canonical = np.sort(edges, axis=1)
    if len(np.unique(canonical, axis=0)) != len(edges):
        raise ValueError("Repeated undirected edge (including reversed duplicates)")
    adjacency = np.zeros((n, n), dtype=int)
    i, j = edges.T
    adjacency[i, j] = adjacency[j, i] = 1
    return validate_adjacency(adjacency, n), {"format": "undirected_edge_list", "node_id_base": base}


def prediction_scores(train, test):
    """Directed score [target,source], then symmetric scores. No truth input."""
    n=train.shape[1]
    mu=train.mean(axis=0)
    scale=np.maximum(train.std(axis=0),EPS)
    a,b=lagged((train-mu)/scale,2)
    c,d=lagged((test-mu)/scale,2)
    a,c=a.reshape(len(a),-1),c.reshape(len(c),-1)
    am,bm=a.mean(axis=0),b.mean(axis=0)
    a,b=a-am,b-bm
    c,d=c-am,d-bm
    # Sufficient statistics for ridge fit and held-out MSE.
    g=a.T@a/len(a)
    h=a.T@b/len(a)
    gt=c.T@c/len(c)
    ht=c.T@d/len(c)
    yy=np.mean(d*d,axis=0)
    def mse(cols, targets):
        cols=np.asarray(cols,dtype=int)
        targets=np.asarray(targets,dtype=int)
        w=np.linalg.solve(g[np.ix_(cols,cols)]+RIDGE*np.eye(len(cols)),h[np.ix_(cols,targets)])
        cross=np.sum(w*ht[np.ix_(cols,targets)],axis=0)
        quad=np.sum(w*(gt[np.ix_(cols,cols)]@w),axis=0)
        return np.maximum(yy[targets]-2*cross+quad,EPS)
    cols=np.arange(2*n)
    targets=np.arange(n)
    full=mse(cols,targets)
    conditional=np.zeros((n,n))
    pair=np.zeros((n,n))
    for j in range(n):
        keep=cols[(cols//2)!=j]
        conditional[:,j]=np.log(mse(keep,targets)/full)
    for i in range(n):
        own=np.arange(2*i,2*i+2)
        restricted=mse(own,[i])[0]
        for j in range(n):
            if i!=j:
                both=np.r_[own,2*j,2*j+1]
                pair[i,j]=np.log(restricted/mse(both,[i])[0])
    centered=test-test.mean(axis=0)
    normalized=centered/np.maximum(np.linalg.norm(centered,axis=0),EPS)
    corr=np.abs(normalized.T@normalized)
    results={"correlation":corr,"pairwise":(pair+pair.T)/2,
             "conditional":(conditional+conditional.T)/2}
    for v in results.values():
        np.fill_diagonal(v,0)
    return results

def ranking_metrics(y,s):
    k=int(y.sum())
    # Fractional precision for ties at the K boundary; deterministic, no label-based ordering.
    cutoff=np.sort(s)[-k]
    above=s>cutoff
    tied=s==cutoff
    precision=(y[above].sum()+(k-above.sum())*y[tied].mean())/k
    return dict(auc=float(roc_auc_score(y,s)),ap=float(average_precision_score(y,s)),
                prevalence=float(y.mean()),precision_at_true_k=float(precision))

def unique(root,name):
    paths=list(root.rglob(name))
    if len(paths)!=1:
        raise ValueError(f"Expected exactly one {name} in {root}, found {len(paths)}")
    return paths[0]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--structure",type=Path,required=True)
    p.add_argument("--network",choices=["R1","R2"],required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--confirm-channel-order",action="store_true",required=True)
    p.add_argument("--mapping-note",required=True)
    p.add_argument("--delimiter",default=None)
    p.add_argument("--structure-delimiter",default=None)
    a=p.parse_args()
    if not a.mapping_note.strip():
        p.error("Mapping evidence or explicit assumption required")
    truth_file=unique(a.structure,"Net_"+a.network[1:]+".dat")
    truth, encoding = decode_topology(np.loadtxt(truth_file, delimiter=a.structure_delimiter))
    if truth.sum() != 84 or np.any(truth.sum(axis=1) == 0):
        raise ValueError("Expected 42 undirected edges and no isolated nodes in this dataset")
    print(f"Physical topology: {encoding}; 28 nodes, 42 edges", flush=True)
    tri=np.triu_indices(28,1)
    y=truth[tri]
    if a.out.exists() and any(a.out.iterdir()):
        raise SystemExit("Output not empty; use a new directory")
    a.out.mkdir(parents=True,exist_ok=True)
    hashes={"structure/"+truth_file.name:digest(truth_file)}
    rows=[]; metrics=[]
    for index in INDICES:
        records=[]
        for repeat in (1,3):
            f=unique(a.data,f"ST_{index}_{repeat}.dat")
            hashes[str(f.relative_to(a.data))]=digest(f)
            records.append(load(f,a.delimiter))
        print(f"{a.network} index={index}",flush=True)
        methods=prediction_scores(*records)
        fig,axes=plt.subplots(1,4,figsize=(14,4))
        axes[0].imshow(truth,cmap="gray_r",vmin=0,vmax=1)
        axes[0].set_title("Physical wiring")
        for ax,(method,matrix) in zip(axes[1:],methods.items()):
            v=matrix[tri]
            metrics.append(dict(network=a.network,index=index,method=method,**ranking_metrics(y,v)))
            for i,j,label,score in zip(*tri,y,v):
                rows.append(dict(network=a.network,index=index,method=method,node_i=int(i+1),node_j=int(j+1),physical_edge=int(label),score=float(score)))
            cutoff=np.sort(v)[-int(y.sum())]
            # Ties may yield >K edges; ranking metric uses fractional tie treatment.
            predicted=(matrix>=cutoff).astype(int)
            np.fill_diagonal(predicted,0)
            ax.imshow(predicted,cmap="gray_r",vmin=0,vmax=1)
            ax.set_title(method+" (oracle K)")
        for ax in axes:
            ax.set_xlabel("Node index (0-based plot)")
        fig.suptitle(f"{a.network} | nominal coupling index {index}")
        fig.tight_layout()
        fig.savefig(a.out/f"topology-{index:03d}.png",dpi=140)
        plt.close(fig)
    for name,data in [("edges.csv",rows),("metrics.csv",metrics)]:
        with (a.out/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]))
            w.writeheader();w.writerows(data)
    primary={m["method"]:m for m in metrics if m["index"]==20}
    passed=primary["conditional"]["auc"]>=.8 and primary["conditional"]["ap"]>max(primary["correlation"]["ap"],primary["pairwise"]["ap"])
    meta=dict(dataset="10.5281/zenodo.3521009",network=a.network,indices=INDICES,primary_index=20,
              primary_pass=bool(passed),physical_edges=int(y.sum()),candidate_pairs=len(y),
              topology_encoding=encoding,
              train_repeat=1,test_repeat=3,lag=2,ridge=RIDGE,mapping_note=a.mapping_note,
              git_commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
              numpy=np.__version__,sha256=hashes,metrics=metrics,
              caveat="Structural ranking, not causal identification. K is oracle; ties in plots may exceed K.")
    (a.out/"run.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"primary":primary,"primary_pass":bool(passed)},indent=2))

if __name__=="__main__":
    main()
