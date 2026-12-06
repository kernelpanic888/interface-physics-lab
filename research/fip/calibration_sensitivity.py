"""Recompute the four fixed FIP-41 probabilities across calibrations."""
import json
import sys
from pathlib import Path
import numpy as np
from rudinger_counts import read_counts

root=Path(__file__).resolve().parent
design=json.loads((root/"independent_run_design.json").read_text())
targets=[design[group][k] for group in ("low","high") for k in ("a","b")]
digest,member,delays,counts=read_counts(Path(sys.argv[1]))
fid=["","xx","xxx","yyy"]
words=sorted({p+g+m for p in fid for m in fid for g in ("","i","x","y")})
assert set(words).isdisjoint(targets)
indices={g:np.array([[words.index(p+g+m) for p in fid] for m in fid]) for g in ("","x","y")}

def fit(probs):
    gram=probs[:,indices[""]]
    ok=np.linalg.matrix_rank(gram)==4
    ops={g:probs[ok][:,indices[g]]@np.linalg.inv(gram[ok]) for g in "xy"}
    values=[]
    for word in targets:
        state=gram[ok,:,0:1]
        for g in word:
            state=ops[g]@state
        values.append(state[:,0,0])
    return np.column_stack(values),ok

def summarize(values):
    low,high=contrasts(values).T
    return dict(n=len(low),low=np.quantile(low,[0,.025,.5,.975,1]).tolist(),
                high=np.quantile(high,[0,.025,.5,.975,1]).tolist(),
                low_pass=int(sum(low<=.05)),high_pass=int(sum(high>=.25)),
                both=int(sum((low<=.05)&(high>=.25))),ordered=int(sum(high>low)),
                outside=int(np.any((values<0)|(values>1),axis=1).sum()))

def contrasts(values):
    return abs(values[:,::2]-values[:,1::2])

k=np.array([counts[w][:,0] for w in words]).T
n=np.array([counts[w].sum(axis=1) for w in words]).T
ref=delays.index(500)
v,ok=fit(k/n)
assert len(delays)==39 and ok.all()
assert np.allclose(v[ref],[design[g][p] for g in ("low","high") for p in ("pa","pb")],atol=1e-12,rtol=0)
rng=np.random.default_rng(42001)
samples=rng.binomial(n[ref],k[ref]/n[ref],size=(10000,len(words)))
boot,ok=fit(samples/n[ref])
result=dict(archive=digest,member=member,words=words,targets=targets,delays=delays,
            calibration_counts=k.tolist(),totals=n.tolist(),forecast=v.tolist(),
            measured={w:counts[w].tolist() for w in targets if w in counts},
            other=summarize(np.delete(v,ref,axis=0)),bootstrap=summarize(boot),singular=int(sum(~ok)))
print(result["other"],result["bootstrap"],result["singular"],list(result["measured"]))
(root/"calibration_sensitivity.json").write_text(json.dumps(result,indent=2)+"\n")
