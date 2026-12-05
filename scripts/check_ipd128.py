"""Track opposing/aligned residence and amplitude around observed transitions."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert,butter,sosfiltfilt,sosfilt
from numpy.lib.stride_tricks import sliding_window_view
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
source=Path("results/IPD-111-parent-drive")
out=Path("results/IPD-128-parity")
out.mkdir(exist_ok=False)
raw=Path("data/raw/ipd111")
cal=json.loads((source/"calibration.json").read_text())
target=json.loads(Path("results/IPD-80-zero-calibration/calibration.json").read_text())["target_mean"]
sos=butter(3,1500,fs=30000,output="sos")
rows,events,inputs=[],[],{}
def track(path):
    inputs[str(path)]=digest(path);return path
def analytic(y,center):
    f=np.arange(15001)
    band=np.fft.irfft(np.fft.rfft(y)*(abs(f-center)<=10),n=30000)
    return hilbert(band)[6000:27000]
def block(x):return x.reshape(70,300).mean(axis=1)
def envelope(y,center,bw=10):
    return sosfilt(butter(2,bw,fs=30000,output='sos'),y*np.exp(-2j*np.pi*center*np.arange(30000)/30000))
def analyze(y,p,key):
    b=envelope(p,1164,20)
    phi=np.unwrap(np.angle(b))+2*np.pi*1164*np.arange(30000)/30000
    t=np.arange(12)-5.5
    parity=(-1.)**np.arange(12);parity-=t*(parity@t)/(t@t);parity/=np.linalg.norm(parity)
    for shift in (-.5,0,.5):
        turns=np.floor((phi-np.pi*(1+shift))/(2*np.pi)).astype(int)
        cross=np.flatnonzero(np.diff(turns)==1)+1
        cross=cross[(cross>=6000)&(cross<=27000)]
        starts,ends=cross[:-1],cross[1:]
        good=(ends-starts>=18)&(ends-starts<=35)
        def extrema(x):
            x=x[cross[0]:cross[-1]]
            idx=starts-cross[0]
            hi=np.maximum.reduceat(x,idx);lo=np.minimum.reduceat(x,idx)
            return hi,hi-lo
        yp,yr=extrema(y);pp,pr=extrema(p)
        n=len(good)//12;valid=good[:n*12].reshape(n,12).all(1)
        def scores(x):
            v=x[:n*12].reshape(n,12)[valid];v=v-v.mean(1,keepdims=True);v-=np.outer(v@t/(t@t),t)
            return (v@parity)/np.maximum(np.linalg.norm(v,axis=1),1e-12)
        for name,x,z in [('peak',yp,pp),('range',yr,pr)]:
            a,b=scores(x),scores(z);ok=(abs(a)>=.5)&(abs(b)>=.5)
            rows.append(dict(**key,shift=shift,metric=name,blocks=len(a),classified=int(ok.sum()),opposed=float(np.mean(ok&(a*b<0))),aligned=float(np.mean(ok&(a*b>0))),leaf_score=float(np.mean(abs(a))),parent_score=float(np.mean(abs(b)))))
for n in range(1,21):
    net=f"R{n}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    cfg=cal[net]
    for index in (5,20,95):
        for rep in (1,3):
            root=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd09")
            voltage=(load(track(unique(root/net,f"ST_{index}_{rep}.dat")))-cfg["mean"])*cfg["gain"]+target
            for leaf in np.flatnonzero(truth.sum(1)==1):
                parent,=np.flatnonzero(truth[leaf]);drive=voltage[:,parent]
                key=dict(network=net,index=index,repeat=rep,leaf=int(leaf),parent=int(parent))
                analyze(voltage[:,leaf],drive,dict(**key,mode="measured",seed=-1))
                for seed in (0,1):
                    y=np.fromfile(track(raw/f"{net}-{index}-{rep}-{leaf}-{seed}.bin"),dtype=np.float64)
                    analyze(y,drive,dict(**key,mode="raw",seed=seed))
assert len(rows)==15120
with (out/'blocks.csv').open('w') as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
