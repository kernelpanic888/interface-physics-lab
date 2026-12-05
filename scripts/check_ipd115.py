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
out=Path("results/IPD-115-pretransition")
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
def envelope(y,center):
    return sosfilt(butter(2,10,fs=30000,output='sos'),y*np.exp(-2j*np.pi*center*np.arange(30000)/30000))[6000:27000]
def analyze(y,p,key,raw_y,raw_p,center):
    cosine=block(np.cos(np.angle(y)-np.angle(p)))
    state=np.where(cosine>=.7,1,np.where(cosine<=-.7,-1,0))
    selected=np.flatnonzero(state)
    switches=[(l,r) for l,r in zip(selected[:-1],selected[1:]) if state[l]!=state[r]]
    a,b=envelope(raw_y,center),envelope(raw_p,center)
    amp=block(abs(a));pamp=block(abs(b))
    delta=block(abs(np.diff(np.unwrap(np.angle(a*np.conj(b))),prepend=np.angle(a[0]*np.conj(b[0])))))*300
    valid=np.ones(70,dtype=bool)
    for l,r in switches:valid[max(0,l-3):min(70,r+4)]=False
    for l,r in switches:
        for lag in (1,2,3):
            t=l-lag
            control=valid & (state==state[l])
            eligible=t>=0 and state[t]==state[l] and control.any()
            row=dict(**key,start=int(l),end=int(r),from_state=int(state[l]),lag=lag,eligible=int(eligible),controls=int(control.sum()))
            for name,f in [('amp',amp),('parent_amp',pamp),('rotation',delta)]:
                row[name]=float(f[t]/max(np.median(f[control]),1e-15)) if eligible else ''
            events.append(row)
    rows.append(dict(**key,switches=len(switches)))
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
                center=(1150+np.argmax(abs(np.fft.rfft(drive))[1150:1181]))/2
                p=analytic(drive,center)
                key=dict(network=net,index=index,repeat=rep,leaf=int(leaf),parent=int(parent))
                analyze(analytic(voltage[:,leaf],center),p,dict(**key,mode="measured",seed=-1),voltage[:,leaf],drive,center)
                for seed in (0,1):
                    y=np.fromfile(track(raw/f"{net}-{index}-{rep}-{leaf}-{seed}.bin"),dtype=np.float64)
                    for mode,v in (("raw",y),("zero_phase",sosfiltfilt(sos,y))):
                        analyze(analytic(v,center),p,dict(**key,mode=mode,seed=seed),v,drive,center)
assert len(rows)==4200
for name,records in (("metrics",rows),("events",events)):
    with (out/f"{name}.csv").open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0]);writer.writeheader();writer.writerows(records)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
