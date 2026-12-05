"""Test spatial antipodal phase structure in the half-frequency component."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology, unique

out=Path("results/IPD-65-phase-groups")
out.mkdir(exist_ok=False)
inputs, rows={}, []

def track(path):
    inputs[str(path)]=digest(path)
    return path

def phasor(spectrum,center,width):
    frequencies=np.arange(len(spectrum))
    filtered=np.fft.irfft(spectrum*(abs(frequencies-center)<=width)[:,None],n=30000,axis=0)
    return np.exp(1j*np.angle(hilbert(filtered,axis=0)[3000:-3000]))

with track(Path("results/IPD-64-subharmonic/metrics.csv")).open() as stream:
    ref={(r["network"],int(r["index"]),int(r["repeat"])):int(r["core_peak"]) for r in csv.DictReader(stream)}

for number in range(11,21):
    net=f"R{number}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{number}.dat"))))
    _, candidates=local_candidates(truth)
    matches=[(e,a,1/len(ps)) for e,ps in candidates.items() for a in ps]
    edges,alternatives=(tuple(np.array([m[i] for m in matches]).T) for i in (0,1))
    weights=np.array([m[2] for m in matches])
    weights/=weights.sum()
    for index in (5,20,95):
        for repeat in (1,2,3):
            root=Path("data/raw/ipd51" if repeat==2 else "data/raw/ipd09")
            voltage=load(track(unique(root/net,f"ST_{index}_{repeat}.dat")))
            spectrum=np.fft.rfft(voltage,axis=0)
            peak=1150+np.argmax(np.sum(abs(spectrum[1150:1181])**2,axis=1))
            assert peak==ref[net,index,repeat]
            for band,center,width in (("half",peak/2,10),("core",peak,20)):
                phase=phasor(spectrum,center,width)
                moment1=np.mean(abs(phase.mean(axis=1)))
                moment2=np.mean(abs((phase**2).mean(axis=1)))
                association=phase.conj().T@phase/len(phase)
                negative=np.zeros((28,28))
                for i in range(28):
                    negative[i]=np.mean((phase[:,i,None].conj()*phase).real<0,axis=0)
                metrics={"cosine":association.real,"negative":negative,"coherence":abs(association)}
                for name,q in metrics.items():
                    e,a=weights@q[edges],weights@q[alternatives]
                    rows.append(dict(network=net,index=index,repeat=repeat,band=band,metric=name,
                                     moment1=moment1,moment2=moment2,edge=e,alternative=a,margin=e-a))
                np.savez_compressed(out/f"{net}-{index}-{repeat}-{band}.npz",association=association,negative=negative)
assert len(rows)==540
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
