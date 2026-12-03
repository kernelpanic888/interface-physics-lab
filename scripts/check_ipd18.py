"""Measure the response to gradually restoring the complementary spectrum."""
import csv
import json
from pathlib import Path
import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-18-mixture")
out.mkdir(exist_ok=False)
hashes, rows, details = {}, [], {}
def track(path):
    hashes[str(path)] = digest(path)
    return path

def split_spectrum(x):
    spectrum = np.fft.rfft(x, axis=0)
    freq = np.fft.rfftfreq(len(x), 1 / 30000)
    mask = (freq >= 1149.99) & (freq <= 1180.01)
    assert mask.sum() == 31
    band_spectrum = spectrum.copy()
    band_spectrum[~mask] = 0
    rest_spectrum = spectrum.copy()
    rest_spectrum[mask] = 0
    band = np.fft.irfft(band_spectrum, n=len(x), axis=0)
    rest = np.fft.irfft(rest_spectrum, n=len(x), axis=0)
    np.testing.assert_allclose(band + rest, x, rtol=0, atol=1e-12)
    np.testing.assert_allclose(np.fft.rfft(band,axis=0),band_spectrum,rtol=0,atol=1e-8)
    np.testing.assert_allclose(np.fft.rfft(rest,axis=0),rest_spectrum,rtol=0,atol=1e-8)
    fraction = float(np.sum(band**2)/np.sum((x-x.mean(0))**2))
    return {"original": (x,1.),"band_only": (band,fraction),"outside_band": (rest,1-fraction)}


reference = track(Path("results/IPD-17-sufficiency/metrics.csv"))
with reference.open() as stream:
    ref = {(r["network"],int(r["index"]),r["setting"]):float(r["D"])
           for r in csv.DictReader(stream)}
ridge_values = (.0001,.01,.1)
for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    for k in (5,20,95):
        components = [split_spectrum(load(track(unique(raw/net,f"ST_{k}_{rep}.dat"))))
                      for rep in (1,3)]
        for weight in (0,.125,.25,.5,1):
            signals = [v["band_only"][0]+weight*v["outside_band"][0] for v in components]
            q,mse = fit_scores(*temporal_design(*signals),ridge_values)
            np.savez_compressed(out/f"{net}-{k}-{weight}.npz",scores=q,mse=mse)
            for j,ridge in enumerate(ridge_values):
                local = ranks(q[j],truth)
                d = float(local.mean())
                if ridge == .01 and weight in (0,1):
                    prior = ref[net,k,"original" if weight==1 else "band_only"]
                    assert np.isclose(d,prior,rtol=0,atol=1e-12), (net,k,d,prior)
                details[f"{net}-{k}-{weight}-{ridge}"] = local.tolist()
                rows.append(dict(network=net,index=k,weight=weight,ridge=ridge,D=d))
        print(net,k,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(details,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
