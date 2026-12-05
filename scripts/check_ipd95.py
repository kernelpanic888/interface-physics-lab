"""Fit rotationally equivariant half-frequency envelope dynamics."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path("results/IPD-95-complex-envelope")
out.mkdir(exist_ok=False)
rows,inputs=[],{}
def track(path):
    inputs[str(path)]=digest(path)
    return path
def envelope(voltage,peak):
    spec=np.fft.rfft(voltage,axis=0);f=np.arange(len(spec))
    time=np.arange(30000)/30000
    components=[]
    for center,width in ((peak/2,10),(peak,20)):
        band=np.fft.irfft(spec*(abs(f-center)<=width)[:,None],n=30000,axis=0)
        components.append((hilbert(band,axis=0)*np.exp(-2j*np.pi*center*time[:,None]))[3000:27000])
    return np.array(components)
def design(components,truth):
    A,B=components
    begin=np.arange(0,len(A)-300,300);end=begin+300
    target=(A[end]-A[begin])/.01
    diff=A@truth.T-A*truth.sum(axis=1)
    terms=(A,abs(A)**2*A,B*A.conj(),diff)
    features=np.stack([np.array([x[i:j].mean(axis=0) for i,j in zip(begin,end)]) for x in terms],axis=-1)
    return features,target
for n in range(1,21):
    net=f"R{n}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    for index in (5,20,95):
        records=[]
        for repeat in (1,2,3):
            raw=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd51" if repeat==2 else "data/raw/ipd09")
            records.append(load(track(unique(raw/net,f"ST_{index}_{repeat}.dat"))))
        spec=np.fft.rfft(records[0],axis=0)
        peak=1150+np.argmax(np.sum(abs(spec[1150:1181])**2,axis=1))
        envelopes=[envelope(y,peak) for y in records]
        scale=np.sqrt(np.mean(abs(envelopes[0])**2,axis=1))
        assert np.all(scale>0)
        designs=[design(x/scale[:,None,:],truth) for x in envelopes]
        features,target=designs[0]
        for count in (0,1,3,4):
            if count:
                x=features[...,:count].reshape(-1,count)
                beta,_,rank,singular=np.linalg.lstsq(x,target.ravel(),rcond=None)
                condition=singular[0]/singular[-1]
            else:
                beta=np.empty(0,dtype=complex);rank=0;condition=0.
            for repeat,(x,y) in enumerate(designs,1):
                error=np.mean(abs(x[...,:count]@beta-y)**2)
                baseline=np.mean(abs(y)**2)
                rows.append(dict(network=net,index=index,repeat=repeat,terms=count,rank=rank,
                                 condition=condition,mse=error,relative_mse=error/baseline,
                                 coefficients=json.dumps([[v.real,v.imag] for v in beta])))
assert len(rows)==720
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
