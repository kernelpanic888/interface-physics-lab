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
out=Path("results/IPD-124-core-response")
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
    a,b=envelope(y,1164,20),envelope(p,1164,20)
    def coeff(u,v):return np.vdot(v,u)/max(np.vdot(v,v).real,1e-20)
    pre=coeff(a[3000:6000],b[3000:6000])
    ae,be=a[6000:27000],b[6000:27000]
    post=coeff(ae,be)
    den=max(np.vdot(ae,ae).real,1e-20)
    rows.append(dict(**key,prefix_gain=abs(pre),prefix_phase=np.angle(pre),eval_gain=abs(post),eval_phase=np.angle(post),gain_ratio=abs(post)/max(abs(pre),1e-20),phase_change=np.angle(post*np.conj(pre)),prefix_error=np.vdot(ae-pre*be,ae-pre*be).real/den,fit_error=np.vdot(ae-post*be,ae-post*be).real/den))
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
assert len(rows)==2520
with (out/'blocks.csv').open('w') as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
