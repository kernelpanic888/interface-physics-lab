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
out=Path("results/IPD-120-occupancy")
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
def envelope(y,center,bw):
    return sosfilt(butter(2,bw,fs=30000,output='sos'),y*np.exp(-2j*np.pi*center*np.arange(30000)/30000))[6000:27000]
def analyze(y,p,key):
    for c in (575,582,590):
        for bw in (5,10,20):
            a,b=envelope(y,c,bw),envelope(p,c,bw)
            cos=block(np.cos(np.angle(a)-np.angle(b)))
            rows.append(dict(**key,center=c,bw=bw,opposed=float(np.mean(cos<=-.7)),aligned=float(np.mean(cos>=.7)),cos=float(np.mean(cos))))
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
assert len(rows)==2520*9
with (out/'blocks.csv').open('w') as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
