"""Check neighboring anchors at a fixed band gain."""
import csv
import json
from pathlib import Path

import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-37-neighbors")
out.mkdir(exist_ok=False)
hashes, rows, local_ranks = {}, [], {}

def track(path):
    hashes[str(path)] = digest(path)
    return path


anchors = (5,20,95,15,25)
with track(Path("results/IPD-27-same-history/metrics.csv")).open() as stream:
    ref = {(r["network"],int(r["index"]),float(r["gain"])):float(r["D"])
           for r in csv.DictReader(stream)}

for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    spectra = np.array([[np.fft.rfft(load(track(unique(raw/net,f"ST_{k}_{rep}.dat"))),axis=0)
                         for rep in (1,3)] for k in anchors])
    assert spectra.shape == (5,2,15001,28)
    core = spectra[:,:,1150:1181]
    low = spectra[:,:,500:750]
    core_power = np.sum(abs(core)**2,axis=2)
    power = np.sum(abs(low)**2,axis=2)
    ratio = power/core_power
    assert np.isfinite(ratio).all() and (ratio>0).all()
    for i,k in enumerate(anchors):
        if k not in (15,20,25):
            continue
        core_only = np.zeros_like(spectra[i])
        low_only = np.zeros_like(spectra[i])
        core_only[:,1150:1181] = core[i]
        low_only[:,500:750] = low[i]*np.sqrt(np.median(ratio[:3],axis=0)/ratio[i])[:,None,:]
        x = np.fft.irfft(core_only,n=30000,axis=1)
        z = np.fft.irfft(low_only,n=30000,axis=1)
        mixed = np.fft.irfft(core_only+low_only,n=30000,axis=1)
        np.testing.assert_allclose(x+z,mixed,atol=1e-12,rtol=0)
        base = temporal_design(*mixed)
        train = 12510+np.arange(5000)
        test = np.arange(20,30000)
        scale = np.maximum(mixed[0].std(axis=0),1e-12)
        difference = x-z
        diff = [np.stack((difference[rep,t-1]/scale,difference[rep,t-2]/scale),axis=-1)
                for rep,t in enumerate((train,test))]
        diff_mean = diff[0].mean(axis=0)
        for gain in (0.,1.):
            a,c = [np.concatenate((summed.reshape(len(summed),28,2),gain*(contra-diff_mean)),
                                  axis=-1).reshape(len(summed),-1)
                   for summed,contra in zip((base[0],base[2]),diff)]
            q,mse = fit_scores(a,base[1],c,base[3],[.01],gram=True)
            local = ranks(q[0],truth)
            d = float(local.mean())
            if k==20:
                assert abs(d-ref[net,k,gain])<1e-12
            key=f"{net}-{k}-{gain}"
            local_ranks[key]=local.tolist()
            rows.append(dict(network=net,index=k,gain=gain,D=d))
            np.savez_compressed(out/f"{key}.npz",scores=q,mse=mse)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(local_ranks,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
