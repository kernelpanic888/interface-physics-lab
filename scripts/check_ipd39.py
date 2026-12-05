"""Predict gain benefit without outcomes from the evaluated network."""
import csv
from pathlib import Path
import numpy as np

def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))

scores = {}
for path in ("results/IPD-34-top-stability/candidates.csv","results/IPD-37-neighbors/metrics.csv"):
    for row in read(path):
        k = row["network"],int(row["index"]),float(row["gain"])
        d = float(row["D"])
        assert k not in scores or abs(scores[k]-d)<1e-12
        scores[k]=d
rows = read("results/IPD-38-signal-routing/evaluation.csv")
anchors = {5,20,95}
def features(row):
    return [float(row["log_ratio"]),float(row["logit_common"])]
def outcome(row):
    n,k=row["network"],int(row["index"])
    return scores[n,k,1.]-scores[n,k,0.]
def expand(z):
    a,b=z.T
    return np.column_stack((a,b,a*a,a*b,b*b))
results=[]
for net in sorted({r["network"] for r in rows}):
    train=[r for r in rows if r["network"]!=net and int(r["index"]) in anchors]
    assert len(train)==27
    raw=np.array([features(r) for r in train])
    center,scale=raw.mean(0),raw.std(0)
    x=expand((raw-center)/scale)
    y=np.array([outcome(r) for r in train])
    xm,ym=x.mean(0),y.mean()
    xc=x-xm
    w=np.linalg.solve(xc.T@xc/len(x)+.1*np.eye(x.shape[1]),xc.T@(y-ym)/len(x))
    for row in rows:
        if row["network"]!=net:
            continue
        test=expand((np.array([features(row)])-center)/scale)
        predicted=float(((test-xm)@w+ym)[0])
        decision=int(predicted>.02)
        actual=outcome(row)
        results.append(dict(network=net,index=int(row["index"]),predicted_delta=predicted,
                            possible_delta=actual,gain=decision,delta=decision*actual,
                            previous_delta=float(row["delta"])))
assert len(results)==38
out=Path("results/IPD-39-benefit-routing")
out.mkdir(exist_ok=False)
with (out/"evaluation.csv").open("x") as stream:
    writer=csv.DictWriter(stream,fieldnames=results[0])
    writer.writeheader()
    writer.writerows(results)
for k in (5,15,20,25,95):
    v=[r for r in results if r["index"]==k]
    print(k,[(r["network"],round(r["predicted_delta"],3),round(r["delta"],4)) for r in v],
          "mean",np.mean([r["delta"] for r in v]))
