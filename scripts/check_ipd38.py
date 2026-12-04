"""Determine whether repeat-1 signal features identify the middle anchor."""
import csv
import json
from pathlib import Path
import numpy as np
from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique

nets=[f"R{i}" for i in range(11,21)]
anchors=(5,20,95)
features, hashes, scores = {}, {}, {}
for path in ("results/IPD-34-top-stability/candidates.csv","results/IPD-37-neighbors/metrics.csv"):
    with open(path) as stream:
        for r in csv.DictReader(stream):
            n,k,g=r["network"],int(r["index"]),float(r["gain"])
            if g in (0.,1.):
                d=float(r["D"])
                assert (n,k,g) not in scores or abs(scores[n,k,g]-d)<1e-12
                scores[n,k,g]=d
for n in nets:
    for k in anchors+((15,25) if n in nets[:4] else ()):
        path=unique(Path("data/raw/ipd09")/n,f"ST_{k}_1.dat")
        hashes[str(path)]=digest(path)
        x=load(path)
        assert x.shape==(30000,28)
        spec=np.fft.rfft(x,axis=0)
        core=spec[1150:1181]
        power=np.mean(np.sum(abs(core)**2,axis=0))
        ratio=np.sum(abs(spec[500:750])**2)/(28*power)
        common=np.clip(np.sum(abs(core.mean(axis=1))**2)/power,1e-12,1-1e-12)
        features[n,k]=np.array([np.log(ratio),np.log(common/(1-common))])
rows=[]
for n in nets:
    train=np.array([[features[m,k] for k in anchors] for m in nets if m!=n])
    sd=train.reshape(-1,2).std(axis=0)
    assert np.all(sd>0)
    centroids=train.mean(axis=0)
    for (m,k),v in features.items():
        if m!=n:
            continue
        distance=np.sum(((centroids-v)/sd)**2,axis=1)
        predicted=anchors[int(np.argmin(distance))]
        gain=float(predicted==20)
        rows.append(dict(network=n,index=k,predicted=predicted,gain=gain,log_ratio=v[0],
                         logit_common=v[1],delta=scores[n,k,gain]-scores[n,k,0.]))
out=Path("results/IPD-38-signal-routing")
out.mkdir(exist_ok=False)
assert len(rows)==38
with (out/"evaluation.csv").open("x") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
for k in (5,15,20,25,95):
    print(k,[(r["network"],r["predicted"],round(r["delta"],4)) for r in rows if r["index"]==k])
