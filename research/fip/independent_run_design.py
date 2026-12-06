"""Generate FIP-41 circuits and compute fixed-sample power without Monte Carlo."""
import itertools
import json
from pathlib import Path
import numpy as np
from scipy.stats import beta, binom
from ion_readout_transfer import cal, predict

root=Path(__file__).resolve().parent
prior=json.loads((root/"ion_readout_transfer.json").read_text())
exclude=set(cal) | set().union(*(set(row["counts"]) for row in prior["rows"]))
exclude.update(["xxyx","xyxx","xxyyxx","xyxyxx"])
parts=["".join(t) for n in (1,2,3) for t in itertools.product("xy",repeat=n)]
choices=[]
for prefix in parts:
    candidates=[]
    for suffix in parts:
        a,b=[prefix+order+suffix for order in ["xy","yx"]]
        pa,pb=predict(a),predict(b)
        if a in exclude or b in exclude or not (0<=pa<=1 and 0<=pb<=1):
            continue
        candidates.append(dict(a=a,b=b,suffix=suffix,pa=pa,pb=pb,contrast=abs(pa-pb)))
    for low,high in itertools.product(candidates,repeat=2):
        if low["contrast"]<=.02 and high["contrast"]>=.35:
            length=sum(len(row[key]) for row in (low,high) for key in ("a","b"))
            choices.append(((length,low["contrast"],-high["contrast"],prefix,low["suffix"],high["suffix"]),low,high))
key,low,high=min(choices,key=lambda c:c[0])

def endpoints(n):
    k=np.arange(n+1)
    lo=np.zeros(n+1)
    hi=np.ones(n+1)
    lo[1:]=beta.ppf(.0125,k[1:],n-k[1:]+1)
    hi[:-1]=beta.ppf(.9875,k[:-1]+1,n-k[:-1])
    return lo,hi

def power(n,pa,pb,margin,large,lo,hi):
    k=np.arange(n+1)
    a=binom.pmf(k,n,pa)
    if large:
        # Either sign of the difference interval lies beyond the margin.
        last=np.searchsorted(hi,lo-margin,"left")-1
        first=np.searchsorted(lo,hi+margin,"right")
        accepted=binom.cdf(last,n,pb)+binom.sf(first-1,n,pb)
    else:
        first=np.searchsorted(lo,hi-margin,"left")
        last=np.searchsorted(hi,lo+margin,"right")-1
        accepted=np.where(last>=first,binom.cdf(last,n,pb)-binom.cdf(first-1,n,pb),0.)
    total=float(a@accepted)
    assert -1e-12 <= total <= 1+1e-12
    return min(1.,max(0.,total))

scenarios=dict(frozen_low=(low["pa"],low["pb"]),equal=(.5,.5),two_points=(.51,.49),four_points=(.52,.48),frozen_high=(high["pa"],high["pb"]))
# Verify both ordering inequalities against exhaustive joint enumeration.
n=40
lo,hi=endpoints(n)
for large in (True,False):
    lower,upper=lo[:,None]-hi,hi[:,None]-lo
    accept=((lower>.25)|(upper<-.25)) if large else ((lower>=-.5)&(upper<=.5))
    a,b=.65,.35
    exact=binom.pmf(np.arange(n+1),n,a)@accept@binom.pmf(np.arange(n+1),n,b)
    assert abs(exact-power(n,a,b,.25 if large else .5,large,lo,hi))<1e-12
rows=[]
for n in [512,1024,2048,4096,8192,16384,32768]:
    lo,hi=endpoints(n)
    scores={name:power(n,a,b,.25 if name=="frozen_high" else .05,name=="frozen_high",lo,hi)
            for name,(a,b) in scenarios.items()}
    rows.append(dict(n=n,**scores))
chosen=next((r for r in rows if min(r[k] for k in ["equal","two_points","frozen_low"])>=.9),None)
result=dict(prefix=key[3],low=low,high=high,eligible_designs=len(choices),scenarios=scenarios,power=rows,chosen=chosen)
print(json.dumps(result,indent=2))
(root/"independent_run_design.json").write_text(json.dumps(result,indent=2)+"\n")
