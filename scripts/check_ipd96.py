"""Measure graph spectral energy of core and half-frequency components."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path("results/IPD-96-graph-modes")
out.mkdir(exist_ok=False)
rows,details,inputs=[],[],{}
def track(path):
    inputs[str(path)]=digest(path)
    return path
for n in range(1,21):
    net=f"R{n}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    lap=np.diag(truth.sum(axis=1))-truth
    eigenvalues,vectors=np.linalg.eigh(lap)
    for index in (5,20,95):
        for dataset in (("measured",) if n<=10 else ("measured","homogeneous","heterogeneous")):
            for repeat in ((1,2,3) if dataset=="measured" else (1,3)):
                if dataset=="measured":
                    root=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd51" if repeat==2 else "data/raw/ipd09")
                    voltage=load(track(unique(root/net,f"ST_{index}_{repeat}.dat")))
                    lo,hi=1150,1180
                else:
                    root=Path("data/raw/ipd83" if dataset=="homogeneous" else "data/raw/ipd86")
                    voltage=np.fromfile(track(root/f"{net}-{repeat}-{index}.bin"),dtype=np.float64).reshape(30000,28)
                    lo,hi=900,1400
                spec=np.fft.rfft(voltage,axis=0)
                peak=lo+np.argmax(np.sum(abs(spec[lo:hi+1])**2,axis=1))
                f=np.arange(len(spec))
                for band,center,width in (("half",peak/2,10),("core",peak,20)):
                    component=np.fft.irfft(spec*(abs(f-center)<=width)[:,None],n=30000,axis=0)
                    analytic=hilbert(component,axis=0)[3000:27000]
                    for mode,x in (("phase",np.exp(1j*np.angle(analytic))),
                                   ("amplitude",analytic/np.sqrt(np.mean(abs(analytic)**2,axis=0)))):
                        coeff=x@vectors
                        energy=np.mean(abs(coeff)**2,axis=0)
                        total=np.mean(np.sum(abs(x)**2,axis=1))
                        np.testing.assert_allclose(energy.sum(),total,rtol=1e-12)
                        fraction=energy/total
                        rayleigh=fraction@eigenvalues
                        quadratic=np.mean(np.sum((x@lap)*x.conj(),axis=1)).real/total
                        np.testing.assert_allclose(rayleigh,quadratic,atol=1e-12)
                        key=dict(dataset=dataset,network=net,index=index,repeat=repeat,band=band,mode=mode)
                        rows.append(dict(**key,zero=fraction[eigenvalues<1e-10].sum(),high=fraction[-7:].sum(),
                                         rayleigh=rayleigh/eigenvalues.mean()))
                        details.extend(dict(**key,graph_mode=j,eigenvalue=eigenvalues[j],energy=fraction[j]) for j in range(28))
assert len(rows)==1200
for name,records in (("metrics",rows),("modes",details)):
    with (out/f"{name}.csv").open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0]);writer.writeheader();writer.writerows(records)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
