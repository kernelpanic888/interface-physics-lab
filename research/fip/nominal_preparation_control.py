"""Score ideal and previously frozen weights on identical word probabilities."""
from collections import Counter
import hashlib
import json
from math import isclose, sqrt
from pathlib import Path
from statistics import mean
import sys
from ion_readout_transfer import read

root=Path(__file__).parent
def load(name):
    return json.loads((root/name).read_text())

models={"calibrated":load("affine_preparation_design.json")["weights"],
        "nominal":{"xx":[-1,1,1,0],"yyy":[0,1,1,-1]}}
records={}
for ref in load("ion_readout_transfer.json")["rows"][1:]:
    path=Path(sys.argv[1])/ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref["sha256"]
    records[path.name]=read(path,6)

rows=[]
for old in load("affine_preparation_score.json")["rows"]:
    table=records[old["file"]]
    row={k:old[k] for k in ("file","prep","branch","readout","word","disjoint")}
    for name,weights in models.items():
        coefficients=Counter({row["word"]:1})
        for anchor,w in zip(("","x","xxx","y"),weights[row["prep"]]):
            coefficients[anchor+row["branch"]+row["readout"]]-=w
        residual=variance=0.
        for word,c in coefficients.items():
            k,n=table[word]
            p=k/n
            residual+=c*p
            variance+=c*c*p*(1-p)/(n-1)
        forecast=old["observed"]-residual
        if name=="calibrated":
            assert isclose(forecast,old["forecast"],abs_tol=1e-12)
        row[name]=dict(forecast=forecast,sq=residual**2,corrected=residual**2-variance)
    rows.append(row)

def summary(group):
    return {name:dict(rmse=sqrt(mean(r[name]["sq"] for r in group)),
                      corrected_mse=mean(r[name]["corrected"] for r in group),
                      outside=sum(not -1e-12<=r[name]["forecast"]<=1+1e-12 for r in group))
            for name in models}

primary=[r for r in rows if r["disjoint"]]
print(json.dumps(dict(primary=summary(primary),all=summary(rows),
                      by_file={f:summary([r for r in primary if r["file"]==f]) for f in records},
                      by_prep={p:summary([r for r in primary if r["prep"]==p]) for p in models["nominal"]},
                      rows=rows),indent=2))
