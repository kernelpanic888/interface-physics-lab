"""Simulate nominal graph model and compare its phase and rank curves."""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology,unique

out=Path("results/IPD-72-nominal-network")
out.mkdir(exist_ok=False)
raw=Path("data/raw/ipd72")
raw.mkdir(exist_ok=False)
grid=(0.,.05,.1,.15,.2,.3,.5,.75,1.)
rows, phase_rows, inputs=[],[],{}
exe=raw/"circuit"
subprocess.run(["c++","-O3","-std=c++17","scripts/circuit_ipd72.cpp","-o",str(exe)],check=True)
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
    for index,k in enumerate(grid):
        voltages=[]
        for repeat in (1,3):
            rng=np.random.default_rng(np.random.SeedSequence([72,number,index,repeat]))
            initial=rng.uniform(-1,1,size=(28,3));initial[:,2]=rng.uniform(0,.1,size=28)
            init=out/f"{net}-{index}-{repeat}-initial.txt"
            np.savetxt(init,initial,fmt="%.17g")
            path=raw/f"{net}-{index}-{repeat}.bin"
            subprocess.run([str(exe),str(out/f"{net}-adjacency.txt"),str(init),str(path),str(k),"4"],check=True)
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
    print(net,flush=True)
assert len(rows)==90 and len(phase_rows)==180
