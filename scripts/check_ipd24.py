"""Cross donor and recipient bands at matched relative power."""
import csv
import json
from pathlib import Path

import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-24-crossed")
out.mkdir(exist_ok=False)
hashes, rows, local_ranks = {}, [], {}

def track(path):
    hashes[str(path)] = digest(path)
    return path


anchors = (5,20,95)
with track(Path("results/IPD-23-power/metrics.csv")).open() as stream:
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
        for donor in (None,*anchors):
            condition = "core" if donor is None else str(donor)
            target = np.zeros_like(ratio[i]) if donor is None else np.median(ratio,axis=0)
            selected = np.zeros_like(spectra[i])
            selected[:,1150:1181] = core[i]
            if donor is not None:
                donor_i = anchors.index(donor)
                donor_power = power[donor_i]
                scale = np.sqrt(target*core_power[i]/donor_power)
                selected[:,500:750] = low[donor_i]*scale[:,None,:]
            signals = np.fft.irfft(selected,n=30000,axis=1)
            replay = np.fft.rfft(signals,axis=1)
            np.testing.assert_allclose(replay,selected,atol=1e-8,rtol=0)
            actual = np.sum(abs(replay[:,500:750])**2,axis=1)/core_power[i]
            np.testing.assert_allclose(actual,target,atol=1e-13,rtol=1e-10)
            q,mse = fit_scores(*temporal_design(*signals),[.01],gram=True)
            local = ranks(q[0],truth)
            d = float(local.mean())
            if donor is None or donor == k:
                assert abs(d-ref[net,k,"core" if donor is None else "median"])<1e-12
            key=f"{net}-{k}-{condition}"
            local_ranks[key]=local.tolist()
            rows.append(dict(network=net,index=k,condition=condition,D=d,
                             mean_train_ratio=float(actual[0].mean()),mean_test_ratio=float(actual[1].mean())))
            np.savez_compressed(out/f"{key}.npz",scores=q,mse=mse,power_ratio=actual)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(local_ranks,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
