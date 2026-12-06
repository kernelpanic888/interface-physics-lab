"""Shuffle complete passes to test the eight-block variance statistic."""
import json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
data=json.loads((root/"chronological_witness.json").read_text())
rng=np.random.default_rng(55001)
tests=[]
for name,r in data["runs"].items():
    raw=r["raw"]
    assert all(set(v["n"])=={1} for v in raw.values())
    def diff(a,b):
        return np.array(raw[a]["k"])-np.array(raw[b]["k"])
    v=np.column_stack((diff("GxGxGy","Gy"),diff("GxGx","{}")))
    sizes=np.array(r["block_sizes"])
    starts=np.r_[0,np.cumsum(sizes)[:-1]]
    def blocks(arr):
        return np.add.reduceat(arr,starts,axis=0)/sizes[:,None]
    def stat(arr):
        return np.average((blocks(arr)-v.mean(axis=0))**2,axis=0,weights=sizes)
    assert np.allclose(blocks(v),r["blocks"])
    obs=stat(v)
    null=np.array([stat(v[rng.permutation(len(v))]) for _ in range(20000)])
    for i,k in enumerate(("final_y","direct")):
        tests.append(dict(run=name,readout=k,observed=obs[i],quantiles=np.quantile(null[:,i],[.025,.5,.975]).tolist(),
                          p=(1+np.count_nonzero(null[:,i]>=obs[i]-1e-14))/(len(null)+1)))
last=0.
for j,t in enumerate(sorted(tests,key=lambda t:t["p"])):
    last=max(last,min(1.,(len(tests)-j)*t["p"]))
    t["holm"]=last
print([(r["readout"],r["p"],r["holm"]) for r in tests])
(root/"chronological_shuffle.json").write_text(json.dumps(tests,indent=2)+"\n")
