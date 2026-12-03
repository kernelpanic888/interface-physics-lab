"""Refit the estimator on phase surrogates."""
import csv
import json
from pathlib import Path
import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-14-phase")
out.mkdir(exist_ok=False)
hashes, rows, details = {}, [], {}
def track(path):
    hashes[str(path)] = digest(path)
    return path

def rotate(x, seed, shared):
    spectrum = np.fft.rfft(x, axis=0)
    original = spectrum.copy()
    freq = np.fft.rfftfreq(len(x), 1 / 30000)
    mask = (freq >= 1149.99) & (freq <= 1180.01)
    assert mask.sum() == 31
    rng = np.random.default_rng(seed)
    shape = (31, 1 if shared else x.shape[1])
    spectrum[mask] *= np.exp(2j * np.pi * rng.random(shape))
    result = np.fft.irfft(spectrum, n=len(x), axis=0)
    measured = np.fft.rfft(result, axis=0)
    np.testing.assert_allclose(abs(measured), abs(original), rtol=1e-10, atol=1e-9)
    np.testing.assert_allclose(measured[~mask], original[~mask], rtol=1e-10, atol=1e-9)
    if shared:
        np.testing.assert_allclose(
            measured[mask] * measured[mask, :1].conj(),
            original[mask] * original[mask, :1].conj(), rtol=1e-9, atol=1e-7)
    return result

with Path("results/IPD-13-ablation/metrics.csv").open() as stream:
    ref = {(r["network"],int(r["index"])):float(r["D"]) for r in csv.DictReader(stream)
           if r["setting"] == "original"}
for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    for k in (5,20,95):
        xs = [load(track(unique(raw/net,f"ST_{k}_{rep}.dat"))) for rep in (1,3)]
        for seed in range(3):
            for shared in (True,False):
                ys = [rotate(x, [14, int(net[1:]), k, seed, rep], shared)
                      for x,rep in zip(xs,(1,3))]
                q,_ = fit_scores(*temporal_design(*ys),[.01])
                local = ranks(q[0],truth)
                assert len(local)==42 and np.isfinite(local).all()
                d = float(local.mean())
                label = "shared" if shared else "independent"
                details[f"{net}-{k}-{label}-{seed}"] = local.tolist()
                rows.append(dict(network=net,index=k,setting=label,seed=seed,D=d,delta=d-ref[net,k]))
        print(net,k,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(details,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
