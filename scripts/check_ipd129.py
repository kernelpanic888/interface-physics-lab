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
out=Path("results/IPD-129-cycle-response")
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
    turns=np.floor((phi-np.pi)/(2*np.pi)).astype(int)
    cross=np.flatnonzero(np.diff(turns)==1)+1
    cross=cross[(cross>=6000)&(cross<=27000)]
    starts,ends=cross[:-1],cross[1:]
    good=(ends-starts>=18)&(ends-starts<=35)
    def peaks(x):return np.maximum.reduceat(x[cross[0]:cross[-1]],starts-cross[0])
    a,b=np.diff(peaks(y)),np.diff(peaks(p));valid=good[:-1]&good[1:]
    a=a/max(np.sqrt(np.mean(a[valid][:100]**2)),1e-8);b=b/max(np.sqrt(np.mean(b[valid][:100]**2)),1e-8)
    for t in range(103,len(a)-1):
        if not valid[t-3:t+2].all():continue
        rows.append(dict(**key,cycle=t,**{f'a{j}':a[t-j] for j in range(4)},**{f'b{j}':b[t-j] for j in range(4)},target=a[t+1],parent_next=b[t+1]))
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
assert len(rows)>1000000
import gzip
with gzip.open(out/'blocks.csv.gz','wt') as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
