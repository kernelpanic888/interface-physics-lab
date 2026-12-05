"""Simulate an ascending ramp with measured natural-frequency heterogeneity."""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest
from src.evaluate import load
from src.local_geometry import local_candidates
from src.topology import decode_topology,unique

out=Path("results/IPD-86-heterogeneous-ramp")
out.mkdir(exist_ok=False)
raw=Path("data/raw/ipd86")
raw.mkdir(exist_ok=False)
grid=tuple(i/100 for i in range(101))
rows, phase_rows, inputs=[],[],{}
exe=raw/"circuit"
subprocess.run(["c++","-O3","-std=c++17","scripts/circuit_ipd86.cpp","-o",str(exe)],check=True)
def phase_metrics(spectrum,center,width,edges,alternatives,weights):
    selected=abs(np.arange(len(spectrum))-center)<=width
    voltage=np.fft.irfft(spectrum*selected[:,None],n=30000,axis=0)
    phase=np.exp(1j*np.angle(hilbert(voltage,axis=0)[3000:-3000]))
    q=(phase.conj().T@phase/len(phase)).real
    return np.mean(abs(phase.mean(axis=1))),np.mean(abs((phase**2).mean(axis=1))),weights@(q[edges]-q[alternatives])
def write_csv(path,records):
    with path.open("w") as stream:
        w=csv.DictWriter(stream,fieldnames=records[0])
        w.writeheader()
        w.writerows(records)
def peaks(y):
    return 900+np.argmax(abs(np.fft.rfft(y-y.mean(axis=0),axis=0))[900:1401],axis=0)
nominal=[]
for n in range(11,21):
    for rep in (1,3):
        path=Path("data/raw/ipd72")/f"R{n}-0-{rep}.bin"
        inputs[str(path)]=digest(path)
        nominal.extend(peaks(np.fromfile(path,dtype=np.float64).reshape(30000,28)))
nominal_peak=float(np.median(nominal))
calibrations={}
for number in range(11,21):
    net=f"R{number}"
    graph=unique(Path("data/raw/ipd09/structure"),f"Net_{number}.dat")
    truth,_=decode_topology(np.loadtxt(graph))
    inputs[str(graph)]=digest(graph)
    np.savetxt(out/f"{net}-adjacency.txt",truth,fmt="%d")
    _,candidates=local_candidates(truth)
    matches=[(e,a,1/len(ps)) for e,ps in candidates.items() for a in ps]
    edges,alternatives=(tuple(np.array([m[i] for m in matches]).T) for i in (0,1))
    weights=np.array([m[2] for m in matches]);weights/=weights.sum()
    measured=[]
    for repeat in (1,2,3):
        path=unique(Path("data/raw/ipd69")/net,f"ST_0_{repeat}.dat")
        inputs[str(path)]=digest(path)
        measured.append(peaks(load(path)))
    factors=np.median(measured,axis=0)/nominal_peak
    scale_path=out/f"{net}-time-scales.txt"
    np.savetxt(scale_path,factors,fmt="%.17g")
    calibrations[net]={"measured_peaks":[p.tolist() for p in measured],"factors":factors.tolist()}
    for repeat in (1,3):
        init=Path("results/IPD-72-nominal-network")/f"{net}-0-{repeat}-initial.txt"
        inputs[str(init)]=digest(init)
        subprocess.run([str(exe),str(out/f"{net}-adjacency.txt"),str(init),str(raw/f"{net}-{repeat}"),"4",str(scale_path)],check=True)
    for index,k in enumerate(grid):
        voltages=[]
        for repeat in (1,3):
            path=raw/f"{net}-{repeat}-{index}.bin"
            voltage=np.fromfile(path,dtype=np.float64).reshape(30000,28)
            voltages.append(voltage)
            inputs[str(path)]=digest(path)
            spec=np.fft.rfft(voltage,axis=0)
            power=np.sum(abs(spec)**2,axis=1)
            peak=900+np.argmax(power[900:1401]); low=450+np.argmax(power[450:701])
            half=abs(np.arange(len(power))-peak/2)<=10
            h=phase_metrics(spec,peak/2,10,edges,alternatives,weights)
            c=phase_metrics(spec,peak,20,edges,alternatives,weights)
            phase_rows.append(dict(network=net,index=index,K=k,repeat=repeat,core_peak=peak,low_peak=low,
                                   half_fraction=power[half].sum()/power[450:701].sum(),
                                   half_moment1=h[0],half_moment2=h[1],half_margin=h[2],
                                   core_moment1=c[0],core_moment2=c[1],core_margin=c[2]))
        q,mse=fit_scores(*temporal_design(*voltages),[.01],gram=True)
        local=ranks(q[0],truth)
        np.savez_compressed(out/f"{net}-{index}.npz",scores=q,mse=mse,ranks=local)
        rows.append(dict(network=net,index=index,K=k,D=local.mean()))
    write_csv(out/"metrics.csv",rows)
    write_csv(out/"phase.csv",phase_rows)
    (out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
    (out/"calibration.json").write_text(json.dumps({"nominal_peak":nominal_peak,"networks":calibrations},indent=2)+"\n")
    print(net,flush=True)
assert len(rows)==1010 and len(phase_rows)==2020
