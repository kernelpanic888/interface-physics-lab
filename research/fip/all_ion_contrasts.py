"""FIP-47. Evaluate all contrasts with the frozen FIP-46 parameters."""
from collections import defaultdict
import hashlib
from itertools import combinations
import json
from math import log,sqrt
from pathlib import Path
from statistics import mean
import sys
import numpy as np
from bounded_rotation_model import bounded,encode
from ion_readout_transfer import read

root=Path(__file__).resolve().parent
def load(name):
    return json.loads((root/name).read_text())
fits=load("within_ion_forecast.json")
old=load("geometry_disagreement_forecast.json")
hashes={r["file"]:r["sha256"] for r in load("ion_readout_transfer.json")["rows"]}
runs=[]
for fit in fits:
    path=Path(sys.argv[1])/fit["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==hashes[path.name]
    data=read(path,32)
    words=sorted(w for w in data if len(w)>=7 and "i" not in w and w not in (old["a"],old["b"]))
    predictions=dict(zip(words,bounded(np.array(fit["params"]),encode(words))))
    groups=defaultdict(list)
    for w in words:
        x,y,z=0,0,1
        for g in w:
            if g=="x":
                y,z=-z,y
            else:
                x,z=z,-x
        groups[len(w),w.count("x"),z].append(w)
    pairs=[]
    for group in groups.values():
        for a,b in combinations(group,2):
            ka,na=data[a]
            kb,nb=data[b]
            pairs.append(dict(a=a,b=b,predicted=float(predictions[a]-predictions[b]),observed=ka/na-kb/nb))
    assert len(pairs)==fit["eligible"]
    chosen=(fit["a"],fit["b"])
    frozen,=[p for p in pairs if (p["a"],p["b"])==chosen]
    assert abs(frozen["predicted"]-fit["predicted"])<1e-12
    scores={}
    for mode in ("all","exclude_pair","exclude_words"):
        subset=[p for p in pairs if mode=="all" or ((p["a"],p["b"])!=chosen if mode=="exclude_pair" else not set(chosen).intersection((p["a"],p["b"])))]
        scores[mode]=dict(n=len(subset),model=mean((p["predicted"]-p["observed"])**2 for p in subset),
                          zero=mean(p["observed"]**2 for p in subset))
    coefficients=defaultdict(float)
    for p in pairs:
        coefficient=-2*p["predicted"]/(len(pairs)*len(fits))
        coefficients[p["a"]]+=coefficient
        coefficients[p["b"]]-=coefficient
    bound_term=sum(coef**2/data[w][1] for w,coef in coefficients.items())
    runs.append(dict(file=path.name,pairs=pairs,counts={w:data[w] for w in coefficients},scores=scores,bound_term=bound_term))
summary={}
for mode in runs[0]["scores"]:
    s=[r["scores"][mode] for r in runs]
    summary[mode]=dict(comparisons=sum(v["n"] for v in s),model_rmse=sqrt(mean(v["model"] for v in s)),
                       zero_rmse=sqrt(mean(v["zero"] for v in s)),wins=sum(v["model"]<v["zero"] for v in s))
d=summary["all"]["model_rmse"]**2-summary["all"]["zero_rmse"]**2
radius=sqrt(log(40)*sum(r["bound_term"] for r in runs)/2)
summary["loss_difference"]=dict(estimate=d,interval=[d-radius,d+radius])
print(summary)
print([(r["file"][:10],round(100*sqrt(r["scores"]["all"]["model"]),2),round(100*sqrt(r["scores"]["all"]["zero"]),2)) for r in runs])
(root/"all_ion_contrasts.json").write_text(json.dumps(dict(summary=summary,runs=runs),indent=2)+"\n")
