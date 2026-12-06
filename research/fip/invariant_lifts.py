"""Enumerate reversible lifts and audit the empirical four-fiducial table."""
from pathlib import Path
from itertools import permutations, product
import json
import numpy as np

root=Path(__file__).resolve().parent
states=list(range(4))  # encoded as 2*visible+hidden
def orbits(t):
    unseen=set(states)
    result=[]
    while unseen:
        cycle=[]
        s=min(unseen)
        while s in unseen:
            unseen.remove(s)
            cycle.append(s)
            s=t[s]
        result.append(cycle)
    return result

lifts=[]
for t in permutations(states):
    if any(t[s]//2 != 1-s//2 for s in states):
        continue
    cycles=orbits(t)
    inv=["".join(map(str,f)) for f in product(range(2),repeat=4)
         if all(f[t[s]]==f[s] for s in states)]
    assert len(inv)==2**len(cycles)
    lifts.append(dict(mapping=t,cycles=cycles,binary_invariants=inv))
assert len(lifts)==4
common=set.intersection(*(set(l["binary_invariants"]) for l in lifts))
assert common=={"0000","1111"}
A=(2,3,0,1)
B=(2,3,1,0)
assert len(orbits(A))==2 and len(orbits(B))==1
assert A[A[0]]==0 and B[B[0]]==1
s=json.loads((root/"calibration_sensitivity.json").read_text())
fid=["","xx","xxx","yyy"]
ids=np.array([[s["words"].index(p+m) for p in fid] for m in fid])
tables=np.array(s["calibration_counts"])/np.array(s["totals"])
sv=np.linalg.svd(tables[:,ids],compute_uv=False)
rank=np.linalg.matrix_rank(tables[:,ids])
cond=sv[:,0]/sv[:,-1]
result=dict(lifts=lifts,common=sorted(common),A=A,B=B,delays=s["delays"],singular_values=sv.tolist(),ranks=rank.tolist(),condition=cond.tolist())
(root/"invariant_lifts.json").write_text(json.dumps(result,indent=2)+"\n")
print(len(lifts),[len(r["binary_invariants"]) for r in lifts],np.unique(rank,return_counts=True),min(cond),max(cond),min(sv[:,-1]))
