"""Select gain by forecast error on a disjoint block of repetition 1."""
import csv
import json
from pathlib import Path
from statistics import mean

import numpy as np
from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-29-label-free")
out.mkdir(exist_ok=False)
anchors = (5,20,95)
networks = ("R11","R12","R13","R14")
gains = (0.,.25,.375,.5,.625,.75,.875,1.)
train = np.arange(12510,17510)
valid = np.arange(18000,23000)
assert not set(train).intersection(valid-2)
hashes, errors, chosen = {}, [], {}
for net in networks:
    records = [unique(raw/net,f"ST_{k}_1.dat") for k in anchors]
    hashes.update({str(p):digest(p) for p in records})
    spectra = np.array([np.fft.rfft(load(p),axis=0) for p in records])
    assert spectra.shape == (3,15001,28)
    core = np.zeros_like(spectra)
    core[:,1150:1181] = spectra[:,1150:1181]
    low = np.zeros_like(spectra)
    low[:,500:750] = spectra[:,500:750]
    ratios = (abs(low)**2).sum(axis=1)/(abs(core)**2).sum(axis=1)
    low *= np.sqrt(np.median(ratios,axis=0)/ratios)[:,None,:]
    summed = np.fft.irfft(core+low,n=30000,axis=1)
    difference = np.fft.irfft(core-low,n=30000,axis=1)
    for i,k in enumerate(anchors):
        scale = np.maximum(summed[i].std(axis=0),1e-12)
        response = summed[i]/scale
        contrast = difference[i]/scale
        y = response[train]
        ym = y.mean(axis=0)
        objectives = {}
        for gain in gains:
            def features(t):
                return np.stack((response[t-1],response[t-2],
                                 gain*contrast[t-1],gain*contrast[t-2]),axis=-1).reshape(len(t),-1)
            a = features(train)
            am = a.mean(axis=0)
            a -= am
            w = np.linalg.solve(a.T@a/len(a)+.01*np.eye(a.shape[1]),a.T@(y-ym)/len(a))
            residual = response[valid]-ym-(features(valid)-am)@w
            loss = float(np.mean(residual**2))
            assert np.isfinite(loss)
            objectives[gain] = loss
            errors.append(dict(network=net,index=k,gain=gain,validation_mse=loss))
        chosen[net,k] = min(gains,key=lambda g:(objectives[g],g))

def write(name,rows):
    with (out/name).open("x") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

write("validation.csv",errors)
write("selected.csv",[dict(network=n,index=k,gain=g) for (n,k),g in chosen.items()])

scores = {}
for path in ("results/IPD-27-same-history","results/IPD-28-gain-grid"):
    metrics = Path(path)/"metrics.csv"
    hashes[str(metrics)] = digest(metrics)
    with metrics.open() as stream:
        for row in csv.DictReader(stream):
            scores[row["network"],int(row["index"]),float(row["gain"])] = float(row["D"])
assert len(scores)==len(errors)==96
rows=[]
for n in networks:
    deltas=[scores[n,k,chosen[n,k]]-scores[n,k,0.] for k in anchors]
    rows.append(dict(network=n,weak=deltas[0],middle=deltas[1],strong=deltas[2],
                     passed=deltas[1]>0 and min(deltas[0],deltas[2])>=-.02))
write("evaluation.csv",rows)
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
print(rows)
print([mean(r[k] for r in rows) for k in ("weak","middle","strong")])
