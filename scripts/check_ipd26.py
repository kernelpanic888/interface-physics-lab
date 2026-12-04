"""Shift timing between bands while preserving their spectra."""
import csv
import json
from pathlib import Path

import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-26-split")
out.mkdir(exist_ok=False)
hashes, rows, local_ranks = {}, [], {}

def track(path):
    hashes[str(path)] = digest(path)
    return path


anchors = (5,20,95)
with track(Path("results/IPD-25-alignment/metrics.csv")).open() as stream:
    ref = {(r["network"],int(r["index"]),r["condition"]):float(r["D"])
           for r in csv.DictReader(stream)}

for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    spectra = np.array([[np.fft.rfft(load(track(unique(raw/net,f"ST_{k}_{rep}.dat"))),axis=0)
                         for rep in (1,3)] for k in anchors])
    assert spectra.shape == (3,2,15001,28)
    core = spectra[:,:,1150:1181]
    low = spectra[:,:,500:750]
    core_power = np.sum(abs(core)**2,axis=2)
    power = np.sum(abs(low)**2,axis=2)
    ratio = power/core_power
    assert np.isfinite(ratio).all() and (ratio>0).all()
    for i,k in enumerate(anchors):
        core_only = np.zeros_like(spectra[i])
        low_only = np.zeros_like(spectra[i])
        core_only[:,1150:1181] = core[i]
        low_only[:,500:750] = low[i]*np.sqrt(np.median(ratio,axis=0)/ratio[i])[:,None,:]
        x = np.fft.irfft(core_only,n=30000,axis=1)
        z = np.fft.irfft(low_only,n=30000,axis=1)
        mixed = np.fft.irfft(core_only+low_only,n=30000,axis=1)
        np.testing.assert_allclose(x+z,mixed,atol=1e-12,rtol=0)
        base = temporal_design(*mixed)
        train = 12510+np.arange(5000)
        test = np.arange(20,30000)
        scale = np.maximum(mixed[0].std(axis=0),1e-12)
        def lag_features(arrays, offsets, t):
            return np.stack([array[t-j]/scale for array,j in zip(arrays,offsets)],axis=-1).reshape(len(t),-1)
        for condition, source in (
            ("mixed2",None),("mixed4",(mixed,mixed,mixed,mixed)),("split4",(x,x,z,z))):
            if source is None:
                design = base
            else:
                offsets = (1,2,3,4) if condition=="mixed4" else (1,2,1,2)
                predictors = []
                for rep,t in enumerate((train,test)):
                    predictors.append(lag_features([u[rep] for u in source], offsets, t))
                am = predictors[0].mean(axis=0)
                design = predictors[0]-am,base[1],predictors[1]-am,base[3]
            q,mse = fit_scores(*design,[.001,.01,.1],gram=True)
            for j,ridge in enumerate((.001,.01,.1)):
                local = ranks(q[j],truth)
                d = float(local.mean())
                if condition=="mixed2" and ridge==.01:
                    assert abs(d-ref[net,k,"0"])<1e-12
                key=f"{net}-{k}-{condition}-{ridge}"
                local_ranks[key]=local.tolist()
                rows.append(dict(network=net,index=k,condition=condition,ridge=ridge,D=d))
            np.savez_compressed(out/f"{net}-{k}-{condition}.npz",scores=q,mse=mse)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(local_ranks,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
