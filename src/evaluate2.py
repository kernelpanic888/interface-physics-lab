"""IPD-02: two-sided residual and cross-predictive detection."""
import argparse
import csv
import json
import subprocess
from pathlib import Path
import numpy as np
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .baseline import AutonomousModel, lagged
from .detector import scores, threshold, windowed
from .evaluate import inventory, load
from .inspect_data import digest

EPS = 1e-12
WINDOW = 500
LAG = 8

def two_sided(r):
    return np.abs(np.log(np.maximum(r, EPS)))

def ridge_fit(a, b):
    # Center predictors/targets; intercept is unpenalized.
    am, bm = a.mean(axis=0), b.mean(axis=0)
    z = a-am
    w = np.linalg.solve(z.T@z/len(z)+.01*np.eye(z.shape[1]), z.T@(b-bm)/len(z))
    return w, am, bm

def cross_gain(x, window=WINDOW, offset=LAG):
    """Fit on first half; score only second half, with lagged observations."""
    half = len(x)//2
    train, test = x[:half], x[half:]
    mean = train.mean(axis=0)
    scale = np.maximum(train.std(axis=0), EPS)
    a, b = lagged((train-mean)/scale, 2)
    c, d = lagged((test-mean)/scale, 2)
    af, cf = a.reshape(len(a),-1), c.reshape(len(c),-1)
    w, am, bm = ridge_fit(af,b)
    full = d-((cf-am)@w+bm)
    own = np.empty_like(d)
    for i in range(d.shape[1]):
        w, am, bm = ridge_fit(a[:,i,:],b[:,i])
        own[:,i] = d[:,i]-((c[:,i,:]-am)@w+bm)
    own, full = own[offset-2:], full[offset-2:]
    e0 = np.mean(windowed(own,window)**2,axis=(1,2))
    e1 = np.mean(windowed(full,window)**2,axis=(1,2))
    return np.log(np.maximum(e0,EPS)/np.maximum(e1,EPS))

def all_scores(model,x):
    s = scores(model,x[len(x)//2:],WINDOW)
    s["two_sided"] = two_sided(s["residual"])
    s["cross_gain"] = cross_gain(x)
    return s

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--network",required=True)
    p.add_argument("--confirm-zero-index",type=int,choices=[0],required=True)
    p.add_argument("--delimiter",default=None)
    a=p.parse_args()
    files=inventory(a.data)
    if a.out.exists() and any(a.out.iterdir()):
        raise SystemExit("Output not empty; use a new directory")
    a.out.mkdir(parents=True,exist_ok=True)
    hashes={}
    def read(key):
        f=files[key]
        hashes[str(f.relative_to(a.data))]=digest(f)
        return load(f,a.delimiter)
    model=AutonomousModel(lag=LAG,ridge=.01).fit(read((0,1)))
    cal=all_scores(model,read((0,2)))
    limits={k:threshold(v) for k,v in cal.items()}
    rows=[]; groups=[]
    for i in range(101):
        print(f"Condition {i}/100",flush=True)
        for k,v in all_scores(model,read((i,3))).items():
            alarms=v>limits[k]
            for j,(s,alarm) in enumerate(zip(v,alarms)):
                rows.append(dict(index=i,kappa=i/100,window=j,method=k,score=float(s),alarm=int(alarm)))
            groups.append(dict(index=i,kappa=i/100,method=k,median=float(np.median(v)),alarm_fraction=float(alarms.mean())))
    for name,data in [("windows.csv",rows),("conditions.csv",groups)]:
        with (a.out/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]))
            w.writeheader(); w.writerows(data)
    metrics={}
    for k in limits:
        rr=[r for r in rows if r["method"]==k]
        gg=[g for g in groups if g["method"]==k]
        med=np.array([g["median"] for g in gg])
        rho=float(spearmanr(np.arange(101),med).statistic) if np.ptp(med)>0 else None
        metrics[k]=dict(auc_descriptive=float(roc_auc_score([r["index"]>0 for r in rr],[r["score"] for r in rr])),
                        fpr=gg[0]["alarm_fraction"],threshold=limits[k],spearman_descriptive=rho)
        fig,ax=plt.subplots(figsize=(8,4))
        ax.plot([g["kappa"] for g in gg],med)
        ax.axhline(limits[k],linestyle="--",label="zero repeat 2 threshold")
        ax.set(xlabel="Nominal coupling index / 100",ylabel=k)
        ax.legend();fig.tight_layout();fig.savefig(a.out/(k+".png"),dpi=140);plt.close(fig)
    meta=dict(dataset="10.5281/zenodo.3521009",network=a.network,zero_index=0,
              stage="exploratory" if a.network.upper()=="R1" else "replication candidate",
              train_repeat=1,calibration_repeat=2,test_repeat=3,window=WINDOW,lag=LAG,
              ridge=.01,quantile=.95,git_commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
              numpy=np.__version__,sha256=hashes,metrics=metrics,
              caveat="Dependent windows; cross-model fitted per recording first half; no causal or onset claim.")
    (a.out/"run.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(json.dumps(metrics,indent=2))

if __name__=="__main__":
    main()
