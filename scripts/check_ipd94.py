"""Compare local cross-frequency and neighbor phase terms."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path("results/IPD-94-cross-frequency")
out.mkdir(exist_ok=False)
inputs,rows={},[]
def track(path):
    inputs[str(path)]=digest(path)
    return path
def design(voltage,truth):
    frequency=np.fft.rfft(voltage,axis=0)
    peak=1150+np.argmax(np.sum(abs(frequency[1150:1181])**2,axis=1))
    f=np.arange(len(frequency))
    analytic=[]
    for center,width in ((peak/2,10),(peak,20)):
        signal=np.fft.irfft(frequency*(abs(f-center)<=width)[:,None],n=30000,axis=0)
        analytic.append(hilbert(signal,axis=0)[3000:27000])
    half,core=analytic
    phase=np.unwrap(np.angle(half),axis=0)
    begin=np.arange(0,len(phase)-300,300)
    end=begin+300
    target=(phase[end]-phase[begin])/.01
    target-=target.mean(axis=1,keepdims=True)
    amps=[np.maximum(abs(x),.01*np.median(abs(x),axis=0)) for x in analytic]
    amplitude,core_amp=amps
    relative=2*np.angle(half)-np.angle(core)
    features=[np.sin(relative),np.cos(relative),np.log(amplitude/core_amp),np.log(amplitude)]
    unweighted,weighted=[],[]
    for harmonic in (1,2):
        unit=np.exp(1j*harmonic*phase)
        unweighted.append(((unit@truth.T)*unit.conj()).imag)
        combined=np.zeros_like(phase)
        for i in range(28):
            for j in np.flatnonzero(truth[i]):
                combined[:,i]+=np.minimum(amplitude[:,j]/amplitude[:,i],10)*np.sin(harmonic*(phase[:,j]-phase[:,i]))
        weighted.append(combined)
    blocks=[]
    for force in features+weighted+unweighted:
        force=force-force.mean(axis=1,keepdims=True)
        blocks.append(np.array([force[i:j].mean(axis=0) for i,j in zip(begin,end)]))
    return np.stack(blocks,axis=-1),target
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
        modes={"intercept":(),"local":(0,1,2,3),"weighted":(0,1,2,3,4,5),"unweighted":(0,1,2,3,6,7)}
        local_errors={}
        for mode,columns in modes.items():
            columns=list(columns)
            count=len(columns)
            if count:
                x=(features-xmean)[...,columns].reshape(-1,count)
                beta,_,rank,singular=np.linalg.lstsq(x,(target-ymean).ravel(),rcond=None)
                condition=singular[0]/singular[-1]
            else:
                beta=np.empty(0);rank=0;condition=0.
            intercept=ymean-xmean[:,columns]@beta
            for repeat,(x,y) in enumerate(designs,1):
                prediction=x[...,columns]@beta+intercept
                error=np.mean((prediction-y)**2)
                baseline=np.mean((y-ymean)**2)
                if mode=="local":local_errors[repeat]=error
                rows.append(dict(network=net,index=index,repeat=repeat,mode=mode,
                                 coefficients=json.dumps(beta.tolist()),rank=rank,condition=condition,
                                 mse=error,baseline_mse=baseline,relative_mse=error/baseline,
                                 relative_local=error/local_errors[repeat] if mode!="intercept" else ""))
assert len(rows)==720
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
