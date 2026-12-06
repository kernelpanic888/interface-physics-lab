"""FIP-45: design or score a frozen comparison; pass directory of ion runs."""
import hashlib
import itertools
import json
import sys
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta
from ion_readout_transfer import read, short_word

root=Path(__file__).resolve().parent
prior=json.loads((root/"ion_readout_transfer.json").read_text())
fits=json.loads((root/"bounded_channel.json").read_text())
paths=[Path(sys.argv[2])/r["file"] for r in prior["rows"]]
for p,r in zip(paths,prior["rows"]):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==r["sha256"]
forecast_file=root/"geometry_disagreement_forecast.json"

def design():
    available=None
    for p in paths:
        labels={short_word(line.split()[0],12) for line in p.read_text().splitlines() if line.strip() and not line.startswith("#")}
        available=labels if available is None else available & labels
    exclude=set(fits["train"]+fits["test"]+fits["target"]+["xxyx","xyxx","xxyyxx","xyxyxx"])
    exclude.update(w for r in prior["rows"] for w in r["counts"])
    words=sorted(w for w in available if w and "i" not in w and w not in exclude)
    groups={}
    params=np.array([r["params"] for r in fits["rows"]])
    matrices=Rotation.from_rotvec(params[:,:9].reshape(-1,3)).as_matrix().reshape(-1,3,3,3)*params[:,9:12,None,None]
    predicted={}
    for w in words:
        x,y,z=0,0,1
        v=np.tile([0.,0.,1.],(len(params),1))
        for g in w:
            if g=="x":
                y,z=-z,y
            else:
                x,z=z,-x
            v=np.einsum("nij,nj->ni",matrices[:,"ixy".index(g)],v)
        predicted[w]=(params[:,12]*(1+v[:,2])+params[:,13]*(1-v[:,2]))/2
        groups.setdefault((len(w),w.count("x"),z),[]).append(w)
    best=None
    matched=stable=0
    for group in groups.values():
        for a,b in itertools.combinations(group,2):
            diff=predicted[a]-predicted[b]
            matched+=1
            if np.all(diff>0) or np.all(diff<0):
                stable+=1
                key=(-float(min(abs(diff))),len(a),a,b)
                if best is None or key<best:
                    best=key
    assert best is not None
    _,_,a,b=best
    diff=predicted[a]-predicted[b]
    result=dict(words=words,matched=matched,stable=stable,a=a,b=b,nominal=0,median=float(np.median(diff)),per_delay=diff.tolist(),delays=[r["delay"] for r in fits["rows"]])
    forecast_file.write_text(json.dumps(result,indent=2)+"\n")
    print(a,b,min(diff),np.median(diff),max(diff),matched,stable)

def score():
    f=json.loads(forecast_file.read_text())
    rows=[]
    for p in paths:
        counts=read(p,12)
        def prob(w):
            k,n=counts[w]
            return k/n
        sign=int(np.sign(prob("")-prob("xx")))
        assert sign!=0
        data=[counts[w] for w in (f["a"],f["b"])]
        ci=[(beta.ppf(.0125,k,n-k+1) if k else 0.,beta.ppf(.9875,k+1,n-k) if k<n else 1.) for k,n in data]
        interval=sorted(sign*x for x in (ci[0][0]-ci[1][1],ci[0][1]-ci[1][0]))
        obs=sign*(prob(f["a"])-prob(f["b"]))
        rows.append(dict(file=p.name,counts=data,reference=[counts[""],counts["xx"]],sign=sign,observed=obs,interval=interval,nominal_error=-obs,fitted_error=f["median"]-obs))
    print([(round(r["observed"],4),r["interval"]) for r in rows])
    print([np.mean([r[k]**2 for r in rows])**.5 for k in ("nominal_error","fitted_error")])
    (root/"geometry_disagreement_result.json").write_text(json.dumps(rows,indent=2)+"\n")

if sys.argv[1]=="design":
    design()
elif sys.argv[1]=="score":
    score()
