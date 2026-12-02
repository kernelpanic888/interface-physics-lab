"""IPD-01-A: fixed-repeat physical coupling detection benchmark."""
import argparse
import csv
import json
import re
import subprocess
from pathlib import Path
import numpy as np
import sklearn
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score
from .baseline import AutonomousModel
from .detector import scores, threshold
from .inspect_data import digest

def inventory(root):
    records = {}
    for p in sorted(root.rglob("ST_*.dat")):
        m = re.fullmatch(r"ST_(\d+)_(\d+)\.dat",p.name)
        if not m:
            continue
        key = tuple(map(int,m.groups()))
        if key in records:
            raise ValueError(f"Duplicate recording {key}; select one network only")
        records[key] = p
    required = {(0,1),(0,2)} | {(i,3) for i in range(101)}
    if required-records.keys():
        raise ValueError(f"Missing required recording indices: {sorted(required-records.keys())}")
    return records

def load(p, delimiter=None):
    x = np.loadtxt(p,delimiter=delimiter)
    if x.shape != (30000,28) or not np.isfinite(x).all():
        raise ValueError(f"{p}: expected finite 30000 x 28, got {x.shape}")
    return x

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--delimiter",default=None)
    parser.add_argument("--confirm-zero-index",required=True,type=int,choices=[0],
                        help="Explicitly confirm zero index against source and archive")
    args=parser.parse_args()
    files=inventory(args.data)
    if args.out.exists() and any(args.out.iterdir()):
        raise SystemExit("Output directory is not empty; use a new run directory")
    args.out.mkdir(parents=True,exist_ok=True)
    hashes={}
    def read(key):
        p=files[key]
        hashes[str(p.relative_to(args.data))]=digest(p)
        return load(p,args.delimiter)
    model=AutonomousModel(lag=8,ridge=.01).fit(read((0,1)))
    calibration=scores(model,read((0,2)),500)
    limits={k:threshold(v) for k,v in calibration.items()}
    rows=[]
    for i in range(101):
        for method,values in scores(model,read((i,3)),500).items():
            for j,v in enumerate(values):
                rows.append(dict(index=i,kappa=i/100,repeat=3,window=j,method=method,
                                 score=float(v),alarm=int(v>limits[method])))
    def write_csv(name,data):
        with (args.out/name).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    write_csv("windows.csv",rows)
    summary={}
    groups=[]
    for method in limits:
        subset=[r for r in rows if r["method"]==method]
        y=[int(r["index"]>0) for r in subset]
        summary[method]={"auc_descriptive":float(roc_auc_score(y,[r["score"] for r in subset])),
                         "threshold":limits[method],
                         "fpr":float(np.mean([r["alarm"] for r in subset if r["index"]==0]))}
        for i in range(101):
            group=[r for r in subset if r["index"]==i]
            groups.append(dict(method=method,index=i,kappa=i/100,
                               median=float(np.median([r["score"] for r in group])),
                               alarm_fraction=float(np.mean([r["alarm"] for r in group]))))
    write_csv("conditions.csv",groups)
    for method in limits:
        g=[r for r in groups if r["method"]==method]
        med=np.array([r["median"] for r in g])
        # Average ranks handle ties without assuming linear dependence.
        from scipy.stats import spearmanr
        rho=float(spearmanr(np.arange(101),med).statistic) if np.ptp(med)>0 else None
        summary[method]["spearman_descriptive"]=rho
        plt.figure(figsize=(8,4))
        plt.plot([r["kappa"] for r in g],med)
        plt.axhline(limits[method],linestyle="--",label="calibrated alarm threshold")
        plt.xlabel("Nominal coupling index / 100")
        plt.ylabel(method+" window median")
        plt.legend()
        plt.tight_layout()
        plt.savefig(args.out/(method+".png"),dpi=140)
        plt.close()
    try:
        commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()
    except (OSError,subprocess.CalledProcessError):
        commit=None
    meta=dict(dataset="10.5281/zenodo.3521009",network="R1 (operator-selected)",
              zero_index=0,train_repeat=1,calibration_repeat=2,test_repeat=3,
              lag=8,ridge=.01,window=500,quantile=.95,git_commit=commit,
              numpy=np.__version__,sklearn=sklearn.__version__,
              matplotlib=matplotlib.__version__,sha256=hashes,metrics=summary,
              caveat="Descriptive window metrics; dependent windows; no onset prediction.")
    (args.out/"run.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    main()
