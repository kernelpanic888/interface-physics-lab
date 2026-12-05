"""Align half-frequency phase group polarity."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.signal import hilbert

from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-67-group-alignment")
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


with track(Path("results/IPD-66-half-residual/metrics.csv")).open() as stream:
    refs = {(r["network"],int(r["index"])):float(r["D"]) for r in csv.DictReader(stream)
            if r["condition"]=="matched_half"}

for number in range(11, 21):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(raw/"structure", f"Net_{number}.dat"))))
    for index in (5, 20, 95):
        core, low = (np.array(group) for group in zip(
            *(bands(unique(raw/network, f"ST_{index}_{rep}.dat")) for rep in (1, 3))))
        _, vectors = np.linalg.eigh(low[0].T @ low[0])
        direction = vectors[:, -1]
        mode = (low @ direction)[..., None] * direction
        residual = low - mode
        np.testing.assert_allclose(residual @ direction, 0, atol=1e-12)
        np.testing.assert_allclose(mode+residual, low, atol=1e-12)
        core_spec = np.fft.rfft(core[0],axis=0)
        peak = 1150 + np.argmax(np.sum(abs(core_spec[1150:1181])**2,axis=1))
        spectrum = np.fft.rfft(residual,axis=1)
        selected = abs(np.arange(spectrum.shape[1])-peak/2)<=10
        half = np.fft.irfft(spectrum*selected[None,:,None],n=30000,axis=1)
        other = residual-half
        np.testing.assert_allclose(half+other,residual,atol=1e-12)
        energies = np.array([np.sum(x*x,axis=(1,2)) for x in (half,other)])
        assert np.all(energies>0)
        np.testing.assert_allclose(energies.sum(axis=0),np.sum(residual**2,axis=(1,2)),rtol=1e-12)
        target = energies.min(axis=0)
        matched = [x*np.sqrt(target/energy)[:,None,None] for x,energy in zip((half,other),energies)]
        for x in matched:
            np.testing.assert_allclose(np.sum(x*x,axis=(1,2)),target,rtol=1e-12)
        added = matched[0]
        phases = np.exp(1j*np.angle(hilbert(added,axis=1)[:,3000:-3000]))
        _, axes = np.linalg.eigh((phases[0].conj().T@phases[0]).real/len(phases[0]))
        mask = np.where(axes[:,-1]>=0,1.,-1.)
        if np.sum(mask<0)>14:
            mask = -mask
        count = int(np.sum(mask<0))
        masks = {"aligned":np.ones(28),"group":mask}
        for seed in (6701,6702,6703,6704):
            random_mask = np.ones(28)
            random_mask[np.random.default_rng(seed).choice(28,count,replace=False)] = -1
            masks[str(seed)] = random_mask
        power = abs(np.fft.rfft(added,axis=1))**2
        for condition, polarity in masks.items():
            changed = added*polarity
            np.testing.assert_allclose(abs(np.fft.rfft(changed,axis=1))**2,power,atol=1e-10,rtol=1e-10)
            moments = np.mean(abs((phases*polarity).mean(axis=2)),axis=1)
            scores, errors = fit_scores(*temporal_design(*(core+changed)), [.01], gram=True)
            local = ranks(scores[0],truth)
            d = local.mean()
            if condition=="aligned":
                assert d==refs[network,index]
            key = f"{network}-{index}-{condition}"
            np.savez_compressed(out/f"{key}.npz",scores=scores,mse=errors,ranks=local,mask=polarity)
            rows.append(dict(network=network,index=index,condition=condition,D=d,
                             delta_aligned=d-refs[network,index],flips=count if condition!="aligned" else 0,
                             train_moment=moments[0],test_moment=moments[1]))
    print(network,flush=True)

assert len(rows)==180
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
