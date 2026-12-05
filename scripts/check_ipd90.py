"""Transfer half-frequency residual tests to earlier configurations."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.signal import hilbert
from src.local_geometry import local_candidates

from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd90")
out = Path("results/IPD-90-earlier-configurations")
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


phase_rows=[]
def phase_metrics(spectrum,center,width,edges,alternatives,weights):
    mask=abs(np.arange(len(spectrum))-center)<=width
    y=np.fft.irfft(spectrum*mask[:,None],n=30000,axis=0)
    phase=np.exp(1j*np.angle(hilbert(y,axis=0)[3000:-3000]))
    q=(phase.conj().T@phase/len(phase)).real
    return np.mean(abs(phase.mean(axis=1))),np.mean(abs((phase**2).mean(axis=1))),weights@(q[edges]-q[alternatives])

for number in range(1, 11):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"), f"Net_{number}.dat"))))
    _,candidates=local_candidates(truth)
    comparisons=[(e,p,1/len(ps)) for e,ps in candidates.items() for p in ps]
    edges,alternatives=(tuple(np.array([m[i] for m in comparisons]).T) for i in (0,1))
    weights=np.array([m[2] for m in comparisons]);weights/=weights.sum()
    for index in (5, 20, 95):
        voltages=[]
        for repeat in (1,2,3):
            sig=load(track(unique(raw/network,f"ST_{index}_{repeat}.dat")))
            if repeat!=2:voltages.append(sig)
            spectrum=np.fft.rfft(sig,axis=0)
            peak=1150+np.argmax(np.sum(abs(spectrum[1150:1181])**2,axis=1))
            h=phase_metrics(spectrum,peak/2,10,edges,alternatives,weights)
            c=phase_metrics(spectrum,peak,20,edges,alternatives,weights)
            phase_rows.append(dict(network=network,index=index,repeat=repeat,half_moment1=h[0],
                                   half_moment2=h[1],half_margin=h[2],core_margin=c[2]))
        q,mse=fit_scores(*temporal_design(*voltages),[.01],gram=True)
        local=ranks(q[0],truth)
        np.savez_compressed(out/f"{network}-{index}-raw.npz",scores=q,mse=mse,ranks=local)
        rows.append(dict(network=network,index=index,condition="raw",D=local.mean(),
                         train_half_fraction="",test_half_fraction="",matched_train_energy="",matched_test_energy=""))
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
        for condition, voltage in (
            ("core",core), ("original_residual",core+residual),
            ("matched_half",core+matched[0]), ("matched_complement",core+matched[1]),
        ):
            scores, errors = fit_scores(*temporal_design(*voltage), [.01], gram=True)
            local = ranks(scores[0],truth)
            key = f"{network}-{index}-{condition}"
            np.savez_compressed(out/f"{key}.npz", scores=scores, mse=errors, ranks=local,
                                direction=direction, energies=energies)
            rows.append(dict(network=network,index=index,condition=condition,D=local.mean(),
                             train_half_fraction=energies[0,0]/energies[:,0].sum(),
                             test_half_fraction=energies[0,1]/energies[:,1].sum(),
                             matched_train_energy=target[0],matched_test_energy=target[1]))
    print(network,flush=True)

assert len(rows)==150 and len(phase_rows)==90
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
with (out/"phase.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=phase_rows[0]);writer.writeheader();writer.writerows(phase_rows)
