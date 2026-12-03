"""Check sufficiency of complementary spectral components."""
import csv
import json
from pathlib import Path
import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-17-sufficiency")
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

reference = track(Path("results/IPD-13-ablation/metrics.csv"))
with reference.open() as stream:
    ref = {(r["network"],int(r["index"]),r["setting"]):float(r["D"])
           for r in csv.DictReader(stream)}
for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    for k in (5,20,95):
        xs = [load(track(unique(raw/net,f"ST_{k}_{rep}.dat"))) for rep in (1,3)]
        train_components, test_components = map(split_spectrum,xs)
        for label in train_components:
            train,a = train_components[label]
            test,b = test_components[label]
            q,mse = fit_scores(*temporal_design(train,test),[.01])
            local = ranks(q[0],truth)
            d = float(local.mean())
            if label != "band_only":
                prior = ref[net,k,"original" if label=="original" else "peak"]
                assert np.isclose(d,prior,rtol=0,atol=1e-12), (net,k,d,prior)
            np.savez_compressed(out/f"{net}-{k}-{label}.npz", scores=q, mse=mse)
            details[f"{net}-{k}-{label}"] = local.tolist()
            rows.append(dict(network=net,index=k,setting=label,D=d,delta=d-ref[net,k,"original"],retained_train=a,retained_test=b))
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(details,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
