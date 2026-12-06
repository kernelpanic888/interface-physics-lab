"""Fit/design from short words and labels, or score already-frozen predictions."""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import beta
from bounded_rotation_model import encode,bounded
from ion_readout_transfer import read,short_word

root=Path(__file__).resolve().parent
prior=json.loads((root/"ion_readout_transfer.json").read_text())
old=json.loads((root/"geometry_disagreement_forecast.json").read_text())
forecast=root/"within_ion_forecast.json"

def design(path):
    counts=read(path,6)
    train=sorted(counts)
    empirical=np.array([counts[w][0]/counts[w][1] for w in train])
    short=encode(train)
    seed=np.r_[0.,0.,0.,np.pi/2,0.,0.,0.,np.pi/2,0.,.99,.99,.99,.01,.99]
    second=seed.copy()
    second[:9]+=np.array([.03,-.05,.02,-.08,.04,.06,.05,.07,-.04])
    limits=(np.r_[np.full(9,-np.pi),np.zeros(5)],np.r_[np.full(9,np.pi),np.ones(5)])
    fits=[least_squares(lambda p:bounded(p,short)-empirical,s,bounds=limits,max_nfev=300) for s in (seed,second)]
    row=dict(file=path.name,status=[int(f.status) for f in fits],ntrain=len(train))
    usable=[f for f in fits if f.success]
    if not usable:
        return row
    best=min(usable,key=lambda f:f.cost)
    labels={short_word(l.split()[0],32) for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")}
    words=sorted(w for w in labels if w and len(w)>=7 and "i" not in w and w not in (old["a"],old["b"]))
    predictions=dict(zip(words,bounded(best.x,encode(words))))
    groups={}
    for w in words:
        x,y,z=0,0,1
        for g in w:
            if g=="x":
                y,z=-z,y
            else:
                x,z=z,-x
        groups.setdefault((len(w),w.count("x"),z),[]).append(w)
    candidates=[]
    for group in groups.values():
        for i,a in enumerate(group):
            for b in group[i+1:]:
                diff=float(predictions[a]-predictions[b])
                candidates.append((-abs(diff),len(a),a,b,diff))
    _,_,a,b,diff=min(candidates)
    row.update(params=best.x.tolist(),eligible=len(candidates),a=a,b=b,predicted=diff,pa=predictions[a],pb=predictions[b])
    return row

def score(path,row):
    if "a" not in row:
        return row
    counts=read(path,32)
    pairs=[counts[row[key]] for key in ("a","b")]
    ci=[(float(beta.ppf(.05/24,k,n-k+1)) if k else 0.,float(beta.ppf(1-.05/24,k+1,n-k)) if k<n else 1.) for k,n in pairs]
    obs=pairs[0][0]/pairs[0][1]-pairs[1][0]/pairs[1][1]
    return dict(file=path.name,counts=pairs,observed=obs,forecast=row["predicted"],interval=[ci[0][0]-ci[1][1],ci[0][1]-ci[1][0]])

mode=sys.argv[1]
assert mode in ("design","score")
frozen={} if mode=="design" else {r["file"]:r for r in json.loads(forecast.read_text())}
rows=[]
for r in prior["rows"]:
    path=Path(sys.argv[2])/r["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==r["sha256"]
    row=design(path) if mode=="design" else score(path,frozen[path.name])
    rows.append(row)
    print({k:v for k,v in row.items() if k!="params"})
(forecast if mode=="design" else root/"within_ion_result.json").write_text(json.dumps(rows,indent=2)+"\n")
