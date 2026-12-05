"""Measure full coupling curves on retained archives, one network at a time."""
import csv
import json
from pathlib import Path
import subprocess
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology,unique

out=Path("results/IPD-69-full-sweep")
out.mkdir(exist_ok=True)
root=Path("data/raw/ipd69")
root.mkdir(exist_ok=True)

with Path("results/IPD-44-residual-features/metrics.csv").open() as stream:
    baseline={(r["network"],int(r["index"])):float(r["D"]) for r in csv.DictReader(stream) if r["condition"]=="baseline"}

def write_csv(path,rows):
    with path.open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

def phase_metrics(spectrum,center,width,edges,alternatives,weights):
    mask=abs(np.arange(len(spectrum))-center)<=width
    analytic=hilbert(np.fft.irfft(spectrum*mask[:,None],n=30000,axis=0),axis=0)[3000:-3000]
    phase=np.exp(1j*np.angle(analytic))
    q=(phase.conj().T@phase/len(phase)).real
    return [np.mean(abs(phase.mean(axis=1))),np.mean(abs((phase**2).mean(axis=1))),
            weights@(q[edges]-q[alternatives])]

for number in range(11,21):
    net=f"R{number}"
    part=out/net
    part.mkdir(exist_ok=False)
    metadata=json.loads(Path(f"evidence/sources/{net}-archive.json").read_text())
    archive=Path(metadata["local"])
    assert digest(archive)==metadata["sha256"]
    destination=root/net
    destination.mkdir(exist_ok=False)
    subprocess.run(["7zz","x",str(archive),f"-o{destination}","-ir!ST_*.dat"],check=True,capture_output=True)
    graph=unique(Path("data/raw/ipd09/structure"),f"Net_{number}.dat")
    truth,_=decode_topology(np.loadtxt(graph))
    _,candidates=local_candidates(truth)
    matches=[(e,a,1/len(ps)) for e,ps in candidates.items() for a in ps]
    edges,alternatives=(tuple(np.array([m[i] for m in matches]).T) for i in (0,1))
    weights=np.array([m[2] for m in matches])
    weights/=weights.sum()
    inputs={str(graph):digest(graph),"archive_sha256":metadata["sha256"]}
    phase_rows,rank_rows=[],[]
    for index in range(101):
        voltages=[]
        for repeat in (1,2,3):
            path=unique(destination,f"ST_{index}_{repeat}.dat")
            inputs[str(path)]=digest(path)
            voltage=load(path)
            assert voltage.shape==(30000,28)
            if repeat!=2:
                voltages.append(voltage)
            spectrum=np.fft.rfft(voltage,axis=0)
            power=np.sum(abs(spectrum)**2,axis=1)
            peak=1150+np.argmax(power[1150:1181])
            low_peak=500+np.argmax(power[500:750])
            hf=abs(np.arange(len(power))-peak/2)<=10
            values=phase_metrics(spectrum,peak/2,10,edges,alternatives,weights)
            core=phase_metrics(spectrum,peak,20,edges,alternatives,weights)
            phase_rows.append(dict(network=net,index=index,repeat=repeat,core_peak=peak,low_peak=low_peak,
                                   half_fraction=power[hf].sum()/power[500:750].sum(),
                                   half_moment1=values[0],half_moment2=values[1],half_margin=values[2],
                                   core_moment1=core[0],core_moment2=core[1],core_margin=core[2]))
        q,mse=fit_scores(*temporal_design(*voltages),[.01],gram=True)
        local=ranks(q[0],truth)
        d=local.mean()
        if index in (5,20,95):
            assert d==baseline[net,index]
        rank_rows.append(dict(network=net,index=index,D=d))
        np.savez_compressed(part/f"{index}.npz",scores=q,mse=mse,ranks=local)
    assert len(phase_rows)==303 and len(rank_rows)==101
    write_csv(part/"phase.csv",phase_rows)
    write_csv(part/"ranks.csv",rank_rows)
    (part/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
    print(net,flush=True)
