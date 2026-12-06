"""Fit contracted rotation channels; supply the verified FIP-07 archive."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from bounded_rotation_model import bounded, encode, evaluate, gates
from rudinger_counts import read_counts

root=Path(__file__).resolve().parent
sha,member,delays,counts=read_counts(Path(sys.argv[1]))
reference=json.loads((root/"calibration_sensitivity.json").read_text())
train=reference["words"]
test=sorted(set(counts)-set(train))
target=reference["targets"]
assert not set(target)&set(counts)
def linear(cal,design):
    fid=["","xx","xxx","yyy"]
    def table(g):
        return np.array([[cal[p+g+m] for p in fid] for m in fid])
    base=table("")
    inverse=np.linalg.inv(base)
    maps=np.array([table(g)@inverse for g in gates]+[np.eye(4)])
    return evaluate(maps,base[:,0],design)[:,0]
train_design=encode(train)
all_design=encode(test+target)
start=np.r_[0.,0.,0.,np.pi/2,0.,0.,0.,np.pi/2,0.,.99,.99,.99,.99,.01]
second=start.copy()
second[:9]+=np.array([.03,-.05,.02,-.08,.04,.06,.05,.07,-.04])
bounds=(np.r_[np.full(9,-np.pi),np.zeros(5)],np.r_[np.full(9,np.pi),np.ones(5)])
rows=[]
for i,d in enumerate(delays):
    cal={w:counts[w][i,0]/sum(counts[w][i]) for w in train}
    y=np.array(list(cal.values()))
    observed=np.array([counts[w][i,0]/sum(counts[w][i]) for w in test])
    fits=[least_squares(lambda p:bounded(p,train_design)-y,x,bounds=bounds,max_nfev=300) for x in (start,second)]
    row=dict(delay=d,status=[int(f.status) for f in fits],cost=[float(f.cost) for f in fits])
    viable=[f for f in fits if f.success]
    if viable:
        fit=min(viable,key=lambda f:f.cost)
        bp=bounded(fit.x,all_design)
        lp=linear(cal,all_design)
        assert np.all((bp>=-1e-12)&(bp<=1+1e-12))
        assert np.allclose(lp[-4:],reference["forecast"][i])
        row.update(params=fit.x.tolist(),observed=observed.tolist(),bounded=bp.tolist(),linear=lp.tolist(),
                   errors=[float(np.mean((p[:len(test)]-observed)**2)) for p in (bp,lp)],
                   contrasts=abs(bp[-4::2]-bp[-3::2]).tolist())
    rows.append(row)
valid=[r for r in rows if "errors" in r]
other=np.array([r["contrasts"] for r in valid if r["delay"]!=500])
summary=dict(valid=len(valid),holdout=len(test),pooled_rmse=np.sqrt(np.mean([r["errors"] for r in valid],axis=0)).tolist(),
             wins=sum(r["errors"][0]<r["errors"][1] for r in valid),first=next(r.get("contrasts") for r in rows if r["delay"]==500),
             other_min_median_max=np.quantile(other,[0,.5,1],axis=0).tolist(),
             both=int(sum((other[:,0]<=.05)&(other[:,1]>=.25))),ordered=int(sum(other[:,0]<other[:,1])))
print(summary)
(root/"bounded_channel.json").write_text(json.dumps(dict(summary=summary,sha256=sha,member=member,train=train,test=test,target=target,rows=rows),indent=2)+"\n")
