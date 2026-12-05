"""Flip the polarity of matched low-band residuals."""
import csv
import json
from pathlib import Path

import numpy as np

from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-61-residual-polarity")
out.mkdir(exist_ok=False)
inputs, rows = {}, []


def track(path):
    inputs[str(path)] = digest(path)
    return path


def bands(path):
    voltage = load(track(path))
    assert voltage.shape == (30000, 28)
    spectrum = np.fft.rfft(voltage, axis=0)
    components = []
    for lo, hi in ((1150, 1180), (500, 749)):
        masked = np.zeros_like(spectrum)
        masked[lo:hi+1] = spectrum[lo:hi+1]
        components.append(np.fft.irfft(masked, n=len(voltage), axis=0))
    return components


with track(Path("results/IPD-59-residual-transfer/metrics.csv")).open() as stream:
    reference = {(row["network"],int(row["index"]),int(row["donor"])):float(row["D"])
                 for row in csv.DictReader(stream)}
anchors = (5,20,95)
signs = {"aligned":np.ones(28),"global":-np.ones(28)}
for seed in (6101,6102,6103,6104):
    mask = np.ones(28)
    mask[np.random.default_rng(seed).choice(28,14,replace=False)] = -1
    signs[str(seed)] = mask
np.savez_compressed(out/"signs.npz",**signs)

for number in range(11,21):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(raw/"structure", f"Net_{number}.dat"))))
    cores, residuals, native_ratios = {}, {}, []
    for index in anchors:
        core, low = (np.array(group) for group in zip(
            *(bands(unique(raw/network, f"ST_{index}_{rep}.dat")) for rep in (1,3))))
        _, vectors = np.linalg.eigh(low[0].T @ low[0])
        direction = vectors[:, -1]
        mode = (low @ direction)[...,None]*direction
        residual = low-mode
        np.testing.assert_allclose(residual @ direction,0,atol=1e-12)
        cores[index] = core
        residuals[index] = residual
        native_ratios.append(min(np.sum(mode[0]**2),np.sum(residual[0]**2))/np.sum(core[0]**2))
    ratio = np.median(native_ratios)
    assert np.isfinite(ratio) and ratio>0
    for index, core in cores.items():
        energy = np.sum(core**2,axis=(1,2))
        baseline = reference[network,index,0]
        aligned = reference[network,index,index]
        residual = residuals[index]
        added = residual*np.sqrt(ratio*energy/np.sum(residual**2,axis=(1,2)))[:,None,None]
        np.testing.assert_allclose(np.sum(added**2,axis=(1,2))/energy,ratio,rtol=1e-12)
        power = abs(np.fft.rfft(added,axis=1))**2
        eigenvalues = np.linalg.eigvalsh(added.transpose(0,2,1)@added)
        for label, mask in signs.items():
            rotated = added*mask
            np.testing.assert_allclose(abs(np.fft.rfft(rotated,axis=1))**2,
                                       power,rtol=1e-10,atol=1e-10)
            np.testing.assert_allclose(np.linalg.eigvalsh(rotated.transpose(0,2,1)@rotated),
                                       eigenvalues,rtol=1e-10,atol=1e-10)
            if label=="global":
                np.testing.assert_array_equal(rotated.transpose(0,2,1)@rotated,
                                              added.transpose(0,2,1)@added)
            scores, errors = fit_scores(*temporal_design(*(core+rotated)),[.01],gram=True)
            local = ranks(scores[0],truth)
            d = local.mean()
            if label=="aligned":
                np.testing.assert_allclose(d,aligned,atol=1e-12,rtol=0)
            np.savez_compressed(out/f"{network}-{index}-{label}.npz",scores=scores,mse=errors,ranks=local)
            rows.append(dict(network=network,index=index,rotation=label,D=d,
                             delta_core=d-baseline,delta_aligned=d-aligned,added_ratio=ratio))
    print(network,flush=True)

assert len(rows)==180
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
