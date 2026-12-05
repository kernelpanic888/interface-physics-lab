"""Evaluate voltage covariance associations against known graph comparisons."""
import csv
import json
from pathlib import Path

import numpy as np

from src.evaluate import load
from src.explanation import ranks
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology, unique

out = Path("results/IPD-62-residual-association")
out.mkdir(exist_ok=False)
inputs, rows = {}, []


def track(path):
    inputs[str(path)] = digest(path)
    return path


def bands(path):
    voltage = load(track(path))
    spectrum = np.fft.rfft(voltage, axis=0)
    components = []
    for lo, hi in ((1150, 1180), (500, 749)):
        masked = np.zeros_like(spectrum)
        masked[lo:hi+1] = spectrum[lo:hi+1]
        components.append(np.fft.irfft(masked, n=len(voltage), axis=0))
    return components


for number in range(11, 21):
    network = f"R{number}"
    raw = Path("data/raw/ipd09")
    truth, _ = decode_topology(np.loadtxt(track(unique(raw/"structure", f"Net_{number}.dat"))))
    _, candidates = local_candidates(truth)
    for index in (5, 20, 95):
        _, training_low = bands(unique(raw/network, f"ST_{index}_1.dat"))
        _, vectors = np.linalg.eigh(training_low.T @ training_low)
        direction = vectors[:, -1]
        for repeat in (2, 3):
            root = Path("data/raw/ipd51") if repeat == 2 else raw
            core, low = bands(unique(root/network, f"ST_{index}_{repeat}.dat"))
            residual = low - (low @ direction)[:,None]*direction
            np.testing.assert_allclose(residual @ direction, 0, atol=1e-12)
            for component, voltage in (("core",core),("low",low),("residual",residual)):
                corr = np.corrcoef(voltage,rowvar=False)
                assert np.isfinite(corr).all()
                for metric, scores in (("signed",corr),("absolute",abs(corr)),("squared",corr**2)):
                    local = ranks(scores,truth)
                    margin = np.mean([scores[e]-np.mean([scores[p] for p in a])
                                      for e,a in candidates.items() if a])
                    rows.append(dict(network=network,index=index,repeat=repeat,component=component,
                                     metric=metric,D=local.mean(),margin=margin))
                    np.savez_compressed(out/f"{network}-{index}-{repeat}-{component}-{metric}.npz",
                                        scores=scores,ranks=local)
assert len(rows)==540
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
