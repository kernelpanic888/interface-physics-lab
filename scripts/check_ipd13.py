"""Refit the existing estimator after fixed offline spectral ablations."""
import csv
import json
from pathlib import Path
import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-13-ablation")
out.mkdir(exist_ok=False)
settings = {"original": None, "peak": (1150,1180), "lower": (1070,1100), "upper": (1230,1260)}
hashes, rows, details = {}, [], {}
def track(path):
    hashes[str(path)] = digest(path)
    return path

def ablate(x, band):
    if band is None:
        return x, 0.
    spectrum = np.fft.rfft(x, axis=0)
    freq = np.fft.rfftfreq(len(x), 1/30000)
    mask = (freq >= band[0]-.01) & (freq <= band[1]+.01)
    assert mask.sum() == 31
    spectrum[mask] = 0
    result = np.fft.irfft(spectrum, n=len(x), axis=0)
    assert np.max(np.abs(np.fft.rfft(result, axis=0)[mask])) < 1e-8 * np.max(np.abs(spectrum))
    return result, float(np.sum((x-result)**2)/np.sum((x-x.mean(0))**2))

with Path("results/IPD-10-20261203/real/metrics.csv").open() as stream:
    ref = {(r["network"],int(r["index"])):float(r["D"]) for r in csv.DictReader(stream)
           if r["setting"] == "baseline" and float(r["ridge"]) == .01}
for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    for k in (5,20,95):
        xs = [load(track(unique(raw/net,f"ST_{k}_{rep}.dat"))) for rep in (1,3)]
        for label, band in settings.items():
            (train,a),(test,b) = [ablate(x,band) for x in xs]
            q,mse = fit_scores(*temporal_design(train,test),[.01])
            local = ranks(q[0],truth)
            d = float(local.mean())
            if label == "original":
                assert np.isclose(d,ref[net,k],rtol=0,atol=1e-12), (net,k,d,ref[net,k])
            details[f"{net}-{k}-{label}"] = local.tolist()
            rows.append(dict(network=net,index=k,setting=label,D=d,delta=d-ref[net,k],removed_train=a,removed_test=b))
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(details,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
