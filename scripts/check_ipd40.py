"""Check contrast features while predicting original full signals."""
import csv
import json
from pathlib import Path

import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-40-full-target")
out.mkdir(exist_ok=False)
hashes, rows, local_ranks = {}, [], {}

def track(path):
    hashes[str(path)] = digest(path)
    return path


anchors = (5,20,95)
for net in tuple(f"R{i}" for i in range(11,21)):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    records = np.array([[load(track(unique(raw/net,f"ST_{k}_{rep}.dat")))
                         for rep in (1,3)] for k in anchors])
    spectra = np.fft.rfft(records,axis=2)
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
        mixed = records[i]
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
            if gain==0 and k==20:
                reference,_ = fit_scores(*base,[.01])
                np.testing.assert_allclose(q,reference,atol=1e-8,rtol=0)
                np.testing.assert_array_equal(local,ranks(reference[0],truth))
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
