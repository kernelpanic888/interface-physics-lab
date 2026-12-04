"""Compare phase surrogates of the low-frequency component at fixed power."""
import csv
import json
from pathlib import Path

import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-21-low-phase")
out.mkdir(exist_ok=False)
hashes = {}
rows = []
all_ranks = {}
core_band = slice(1150,1181)
low_band = slice(500,750)

def track(path):
    hashes[str(path)] = digest(path)
    return path

def signal(spectrum, seed, shared, core_only=False):
    selected = np.zeros_like(spectrum)
    selected[core_band] = spectrum[core_band]
    if not core_only:
        low = spectrum[low_band]
        if seed is not None:
            rng = np.random.default_rng(seed)
            phase = np.exp(2j*np.pi*rng.random((250,1 if shared else low.shape[1])))
            low = low * phase
        selected[low_band] = low
    x = np.fft.irfft(selected, n=30000, axis=0)
    reconstructed = np.fft.rfft(x, axis=0)
    np.testing.assert_allclose(reconstructed,selected,atol=1e-8,rtol=0)
    if not core_only:
        low = reconstructed[low_band]
        original = spectrum[low_band]
        np.testing.assert_allclose(abs(low),abs(original),atol=1e-8,rtol=0)
        if shared:
            np.testing.assert_allclose(low*low[:,:1].conj(),
                                       original*original[:,:1].conj(),atol=1e-7,rtol=1e-9)
    return x

with track(Path("results/IPD-20-low-bands/metrics.csv")).open() as stream:
    ref = {(r["network"],r["condition"]):float(r["D"]) for r in csv.DictReader(stream)}
for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    spectra = []
    for rep in (1,3):
        x = load(track(unique(raw/net,f"ST_20_{rep}.dat")))
        assert len(x)==30000
        spectra.append(np.fft.rfft(x,axis=0))
    conditions = [("core",None),("native",None)]
    conditions += [(kind,seed) for kind in ("shared","independent") for seed in range(5)]
    for kind,seed in conditions:
        ys = [signal(spec,None if seed is None else [21,int(net[1:]),seed,rep],
                     kind=="shared",core_only=kind=="core") for spec,rep in zip(spectra,(1,3))]
        q,mse = fit_scores(*temporal_design(*ys),[.01])
        local = ranks(q[0],truth)
        d = float(local.mean())
        assert len(local)==42 and np.isfinite(mse).all()
        if seed is None:
            assert abs(d-ref[net,"core" if kind=="core" else "add_L2"])<1e-12
        key = f"{net}-{kind}-{seed}"
        all_ranks[key] = local.tolist()
        rows.append(dict(network=net,condition=kind,seed=seed,D=d))
        np.savez_compressed(out/f"{key}.npz",scores=q,mse=mse)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(all_ranks,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
