"""Evaluate reduced half-phase interaction equations on held-out repeats."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path("results/IPD-93-phase-dynamics")
out.mkdir(exist_ok=False)
inputs,rows={},[]
def track(path):
    inputs[str(path)]=digest(path)
    return path
def design(voltage,truth):
    frequency=np.fft.rfft(voltage,axis=0)
    peak=1150+np.argmax(np.sum(abs(frequency[1150:1181])**2,axis=1))
    mask=abs(np.arange(len(frequency))-peak/2)<=10
    signal=np.fft.irfft(frequency*mask[:,None],n=30000,axis=0)
    phase=np.unwrap(np.angle(hilbert(signal,axis=0)),axis=0)
    phase=phase[3000:27000]
    begin=np.arange(0,len(phase)-300,300)
    end=begin+300
    target=(phase[end]-phase[begin])/.01
    target-=target.mean(axis=1,keepdims=True)
    features=[]
    for harmonic in (1,2):
        unit=np.exp(1j*harmonic*phase)
        force=((unit@truth.T)*unit.conj()).imag
        force-=force.mean(axis=1,keepdims=True)
        features.append(np.array([force[i:j].mean(axis=0) for i,j in zip(begin,end)]))
    return np.stack(features,axis=-1),target
for n in range(1,21):
    net=f"R{n}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    for index in (5,20,95):
        designs=[]
        for repeat in (1,2,3):
            root=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd51" if repeat==2 else "data/raw/ipd09")
            voltage=load(track(unique(root/net,f"ST_{index}_{repeat}.dat")))
            designs.append(design(voltage,truth))
        features,target=designs[0]
        xmean=features.mean(axis=0);ymean=target.mean(axis=0)
        for count in (0,1,2):
            if count:
                x=(features-xmean)[...,:count].reshape(-1,count)
                beta,_,rank,singular=np.linalg.lstsq(x,(target-ymean).ravel(),rcond=None)
                condition=singular[0]/singular[-1]
            else:
                beta=np.empty(0);rank=0;condition=0.
            intercept=ymean-xmean[:,:count]@beta
            for repeat,(x,y) in enumerate(designs,1):
                prediction=x[...,:count]@beta+intercept
                error=np.mean((prediction-y)**2)
                baseline=np.mean((y-ymean)**2)
                rows.append(dict(network=net,index=index,repeat=repeat,harmonics=count,
                                 first=beta[0] if count else "",second=beta[1] if count==2 else "",
                                 rank=rank,condition=condition,mse=error,baseline_mse=baseline,
                                 relative_mse=error/baseline))
assert len(rows)==540
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
