"""Replay the full gain grid on the six already evaluated configurations."""
import csv
import json
from pathlib import Path

import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-33-failure-audit")
out.mkdir(exist_ok=False)
hashes, rows, local_ranks = {}, [], {}

def track(path):
    hashes[str(path)] = digest(path)
    return path


anchors = (5,20,95)
reference = {}
validation = {}
choices = {}
for stage in (31,32):
    for directory,filename,table,value,has_gain in (
        ("holdout","metrics.csv",reference,"D",True),
        ("selection","validation.csv",validation,None,True),
        ("selection","selected.csv",choices,"gain",False),
    ):
        with track(Path(f"results/IPD-{stage}-{directory}")/filename).open() as stream:
            for row in csv.DictReader(stream):
                key = (row["network"],int(row["index"]))
                if has_gain:
                    key += (float(row["gain"]),)
                table[key] = row if value is None else float(row[value])
assert len(choices)==18 and len(validation)==144

for net in ("R15","R16","R17","R18","R19","R20"):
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
        difference = x-z
        diff = [np.stack((difference[rep,t-1]/scale,difference[rep,t-2]/scale),axis=-1)
                for rep,t in enumerate((train,test))]
        diff_mean = diff[0].mean(axis=0)
        for gain in (0.,.25,.375,.5,.625,.75,.875,1.):
            a,c = [np.concatenate((summed.reshape(len(summed),28,2),gain*(contra-diff_mean)),
                                  axis=-1).reshape(len(summed),-1)
                   for summed,contra in zip((base[0],base[2]),diff)]
            q,mse = fit_scores(a,base[1],c,base[3],[.01],gram=True)
            local = ranks(q[0],truth)
            d = float(local.mean())
            lookup = (net,k,gain)
            if lookup in reference:
                assert abs(d-reference[lookup])<1e-12
            v = validation[lookup]
            key=f"{net}-{k}-{gain}"
            local_ranks[key]=local.tolist()
            rows.append(dict(network=net,index=k,gain=gain,D=d,validation_mse=v["validation_mse"],stability=v["stability"],selected=gain==choices[net,k]))
            np.savez_compressed(out/f"{key}.npz",scores=q,mse=mse)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(local_ranks,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
