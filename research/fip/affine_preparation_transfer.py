"""Cross-date forecast using frozen affine preparation coordinates."""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.stats import beta
from ion_readout_transfer import read

root=Path(__file__).parent
records=json.loads((root/"ion_readout_transfer.json").read_text())["rows"]
anchors=["","x","xxx","y"]
targets=["xx","yyy"]
reads=["","x","y"]
mode,directory=sys.argv[1:]
def table(record):
    path=Path(directory)/record["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==record["sha256"]
    return read(path,6)

def freq(t,w):
    k,n=t[w]
    return k/n

def design():
    t=table(records[0])
    def vector(p):
        return [freq(t,p+r) for r in reads]+[1.]
    basis=np.array([vector(p) for p in anchors]).T
    weights={p:np.linalg.solve(basis,vector(p)).tolist() for p in targets}
    return dict(file=records[0]["file"],weights=weights,condition=np.linalg.cond(basis))

def score():
    weights=json.loads((root/"affine_preparation_design.json").read_text())["weights"]
    rows=[]
    used={}
    missing=[]
    for record in records[1:]:
        t=table(record)
        name=record["file"]
        for branch in ("","xx","yy"):
            anchor_menu={p+branch+r for p in anchors for r in reads}
            for p in targets:
                for r in reads:
                    word=p+branch+r
                    ref=[a+branch+r for a in anchors]
                    absent=sorted(({word}|set(ref))-t.keys())
                    if absent:
                        missing.append(dict(file=name,word=word,missing=absent))
                        continue
                    w=np.array(weights[p])
                    assert np.isclose(w.sum(),1)
                    data=np.array([freq(t,k) for k in ref])
                    coeff=Counter({word:1.0})
                    for k,v in zip(ref,w):
                        coeff[k]-=v
                    used.update({(name,k):t[k] for k in coeff})
                    rows.append(dict(file=name,prep=p,branch=branch,readout=r,word=word,
                                     disjoint=word not in anchor_menu,observed=freq(t,word),
                                     forecast=float(data@w),uniform=float(data.mean()),coeff=dict(coeff)))
    tail=.025/len(used)
    intervals={key:(beta.ppf(tail,k,n-k+1) if k else 0,beta.isf(tail,k+1,n-k) if k<n else 1)
               for key,(k,n) in used.items()}
    for row in rows:
        lo=hi=0.
        for k,w in row["coeff"].items():
            ends=np.array(intervals[row["file"],k])*w
            lo+=min(ends)
            hi+=max(ends)
        row["interval"]=[lo,hi]
        assert lo-1e-12<=row["observed"]-row["forecast"]<=hi+1e-12
    def stats(rr):
        return dict(n=len(rr),rmse={m:float(np.sqrt(np.mean([(r["observed"]-r[m])**2 for r in rr])))
                                     for m in ("forecast","uniform")},
                    excludes_zero=sum(not(r["interval"][0]<=0<=r["interval"][1]) for r in rr),
                    outside=sum(not(0<=r["forecast"]<=1) for r in rr))
    primary=[r for r in rows if r["disjoint"]]
    return dict(primary=stats(primary),all=stats(rows),by_file={f["file"]:stats([r for r in primary if r["file"]==f["file"]]) for f in records[1:]},
                unique_counts=len(used),missing=missing,rows=rows)

assert mode in ("design","score")
print(json.dumps(design() if mode=="design" else score(),indent=2))
