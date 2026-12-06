"""One-sided upper bounds on unsigned and signed transmon contrasts."""
import json
from itertools import product
from math import comb,log,sqrt
from pathlib import Path
from statistics import mean
root=Path(__file__).resolve().parent
r=json.loads((root/"joint_transmon_witness.json").read_text())
def upper(samples,absolute,alpha=.025):
    values=[]
    weights=[]
    for a,b in samples:
        na,nb=sum(a),sum(b)
        shift=a[0]/na-b[0]/nb
        values.append(abs(shift) if absolute else shift)
        weights.append(1/na+1/nb)
    value=mean(values)
    margin=sqrt(log(1/alpha)*sum(weights)/2)/len(values)
    return dict(observed=value,margin=margin,upper=value+margin)
# Enumerate the complete two-setting joint distribution at small shot count.
n=4
ps=(.2,.9,.75,.1)
truth=(abs(ps[0]-ps[1])+abs(ps[2]-ps[3]))/2
bad=total=0.
for ks in product(range(n+1),repeat=4):
    mass=1.
    for k,p in zip(ks,ps):
        mass*=comb(n,k)*p**k*(1-p)**(n-k)
    pairs=[((ks[i],n-ks[i]),(ks[i+1],n-ks[i+1])) for i in (0,2)]
    bad+=mass*(upper(pairs,True,.2)["upper"]<truth)
    total+=mass
assert abs(total-1)<1e-12 and bad<=.2
result={}
for key,absolute in [("final_y",True),("direct",False)]:
    rec=r["records"][key]
    result[key]=upper(list(zip(r["counts"][rec["after"]],r["counts"][rec["before"]])),absolute)
result.update(example_miscoverage=bad,joint_pass=result["final_y"]["upper"]<=.05 and result["direct"]["upper"]<-.25)
print(result)
(root/"unsigned_transmon.json").write_text(json.dumps(result,indent=2)+"\n")
