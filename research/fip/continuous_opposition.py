"""FIP-58: matched initial pairs, common gate words, same three readouts."""
import json
from collections import Counter
from math import log,sqrt
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
def load(name):
    return json.loads((root/name).read_text())
train=load("fingerprint_forecast.json")
counts=load("empirical_composition_result.json")["counts"]
target={r["word"]:r for r in load("empirical_composition_result.json")["rows"]}
preps=train["preps"]
ref=np.array(train["reference"])
opp=train["opposites"]
def axis(i,j):
    diff=ref[i]-ref[j]
    return diff/np.linalg.norm(diff)
def fp(w):
    return np.array([counts[w+s][0]/counts[w+s][1] for s in ("","x","y")])
rows=[]
coeff=Counter()
for i,j in enumerate(opp):
    if i>=j:
        continue
    a,b=preps[i],preps[j]
    for wa in sorted(target,key=lambda w:(len(w),w)):
        if not wa.startswith(a):
            continue
        s=wa[len(a):]
        wb=b+s
        if not s or wb not in target:
            continue
        k,l=target[wa]["pred"],target[wb]["pred"]
        assert opp[k]==l
        d0,d1=fp(a)-fp(b),fp(wa)-fp(wb)
        before,after=np.linalg.norm(d0),np.linalg.norm(d1)
        proj=float(d1@axis(k,l)-d0@axis(i,j))
        for w,vec in [(wa,axis(k,l)),(wb,-axis(k,l)),(a,-axis(i,j)),(b,axis(i,j))]:
            for readout,c in zip(("","x","y"),vec):
                coeff[w+readout]+=c
        rows.append(dict(a=a,b=b,s=s,before=before,after=after,change=after-before,projection_change=proj,
                         measured_opposite=opp[target[wa]["measured"]]==target[wb]["measured"]))
assert rows
n=len(rows)
delta=np.array([r["change"] for r in rows])
estim=sum(v*counts[w][0]/counts[w][1] for w,v in coeff.items())/n
assert abs(estim-np.mean([r["projection_change"] for r in rows]))<1e-12
radius=sqrt(log(40)*sum(v*v/counts[w][1] for w,v in coeff.items())/2)/n
summary=dict(n=n,per_pair=dict(Counter(r["a"]+"/"+r["b"] for r in rows)),n_words=len(coeff),
             lengths=[min(len(r["s"]) for r in rows),max(len(r["s"]) for r in rows)],
             signed=np.quantile(delta,[0,.5,1]).tolist(),median_abs=float(np.median(abs(delta))),within=int(sum(abs(delta)<=.05)),
             projected=estim,interval=[estim-radius,estim+radius],opposite=sum(r["measured_opposite"] for r in rows))
print(summary)
(root/"continuous_opposition.json").write_text(json.dumps(dict(summary=summary,rows=rows,weights={w:c/n for w,c in coeff.items()}),indent=2)+"\n")
