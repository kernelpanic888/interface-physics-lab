"""Measure the spectral signature of the same competing pairs across regimes."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.signal import welch, coherence
from src.local_geometry import local_candidates
from src.topology import unique, decode_topology
from src.evaluate import load
from src.inspect_data import digest

raw = Path("data/raw/ipd09")
scores = Path("results/IPD-11-20261203/decomposition")
out = Path("results/IPD-12-spectral")
out.mkdir(exist_ok=False)
hashes, rows, details = {}, [], []
anchors = (5, 20, 95)
params = dict(fs=30000, nperseg=4096, noverlap=2048, window="hann")
def track(path):
    hashes[str(path)] = digest(path)
    return path

for net in ("R11", "R12", "R13", "R14"):
    truth, _ = decode_topology(np.loadtxt(track(unique(raw/"structure", f"Net_{net[1:]}.dat"))))
    matrices = []
    for k in anchors:
        with np.load(track(scores/f"{net}-{k}-source.npz")) as archive:
            matrices.append(archive["scores"])
    _, candidates = local_candidates(truth)
    flips = [(edge, alt) for edge, alts in candidates.items() for alt in alts
             if all((q[edge] > q[alt]) if k != 20 else (q[edge] < q[alt])
                    for k, q in zip(anchors, matrices))]
    if not flips:
        raise ValueError(f"No matched flips for {net}")
    alternatives = sorted({alt for _, alt in flips})
    for rep in (1, 3):
        for k in anchors:
            x = load(track(unique(raw/net, f"ST_{k}_{rep}.dat")))
            f, psd = welch(x, axis=0, **params)
            band = np.flatnonzero((f >= 20) & (f <= 1500))
            pooled = psd.mean(axis=1)
            peak = band[np.argmax(pooled[band])]
            bins = band[np.abs(band-peak)<=1]
            vals = {}
            for i,j in alternatives:
                _, c = coherence(x[:,i],x[:,j],**params)
                vals[i,j] = float(c[bins].mean())
            assert np.isfinite(list(vals.values())).all()
            details.extend(dict(network=net, repeat=rep, index=k, edge=list(map(int,edge)),
                                alternative=list(map(int,alt)), coherence=vals[alt]) for edge,alt in flips)
            rows.append(dict(network=net,repeat=rep,index=k,comparisons=len(flips),unique_pairs=len(alternatives),
                             peak_hz=float(f[peak]),concentration=float(pooled[bins].sum()/pooled[band].sum()),
                             coherence=float(np.mean([vals[a] for _,a in flips]))))
with (out/"summary.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"pairs.json").write_text(json.dumps(details,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
