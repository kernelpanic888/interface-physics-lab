"""Translate the same Fourier coefficients and vary forecast time scales."""
import csv
import json
from pathlib import Path

import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-22-translation")
out.mkdir(exist_ok=False)
shifts = {"core": None, "lower": -250, "native": 0, "upper": 250}
timings = {"baseline": (1,1), "horizon3": (3,1), "gap3": (1,3)}
hashes, rows, local_ranks = {}, [], {}

def track(path):
    hashes[str(path)] = digest(path)
    return path

def translated(x, shift):
    assert len(x)==30000
    spectrum = np.fft.rfft(x,axis=0)
    target = np.zeros_like(spectrum)
    target[1150:1181] = spectrum[1150:1181]
    if shift is not None:
        target[500+shift:750+shift] = spectrum[500:750]
    y = np.fft.irfft(target,n=len(x),axis=0)
    np.testing.assert_allclose(np.fft.rfft(y,axis=0),target,atol=1e-8,rtol=0)
    if shift is not None:
        np.testing.assert_allclose(np.sum(abs(target[500+shift:750+shift])**2,axis=0),
                                   np.sum(abs(spectrum[500:750])**2,axis=0),rtol=1e-13)
    return y

with track(Path("results/IPD-21-low-phase/metrics.csv")).open() as stream:
    ref = {(r["network"],r["condition"]):float(r["D"]) for r in csv.DictReader(stream)
           if r["condition"] in ("core","native")}
for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    for k in (5,20,95):
        xs = [load(track(unique(raw/net,f"ST_{k}_{rep}.dat"))) for rep in (1,3)]
        for condition,shift in shifts.items():
            ys = [translated(x,shift) for x in xs]
            for timing,(h,g) in timings.items():
                design = temporal_design(*ys,h=h,g=g)
                q,mse = fit_scores(*design,[.01],gram=True)
                local = ranks(q[0],truth)
                d = float(local.mean())
                if k==20 and timing=="baseline" and condition in ("core","native"):
                    assert abs(d-ref[net,condition])<1e-12
                if k==20 and timing=="horizon3" and condition=="upper":
                    direct,_ = fit_scores(*design,[.01])
                    np.testing.assert_allclose(q,direct,rtol=0,atol=1e-8)
                    np.testing.assert_array_equal(local,ranks(direct[0],truth))
                assert len(local)==42 and np.isfinite(mse).all()
                key = f"{net}-{k}-{condition}-{timing}"
                local_ranks[key] = local.tolist()
                rows.append(dict(network=net,index=k,condition=condition,timing=timing,D=d))
                np.savez_compressed(out/f"{key}.npz",scores=q,mse=mse)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(local_ranks,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
