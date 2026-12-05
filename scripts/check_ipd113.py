"""Track opposing/aligned residence and amplitude around observed transitions."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert,butter,sosfiltfilt
from numpy.lib.stride_tricks import sliding_window_view
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
source=Path("results/IPD-111-parent-drive")
out=Path("results/IPD-113-phase-switches")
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
def analyze(y,p,key):
    amplitude=block(abs(y));amplitude/=np.median(amplitude)
    pamplitude=block(abs(p));pamplitude/=np.median(pamplitude)
    cosine=block(np.cos(np.angle(y)-np.angle(p)))
    state=np.where(cosine>=.7,1,np.where(cosine<=-.7,-1,0))
    selected=np.flatnonzero(state)
    switch_to_anti=switch_to_aligned=0
    for left,right in zip(selected[:-1],selected[1:]):
        if state[left]==state[right]:continue
        length=right-left+1
        if state[right]==-1:switch_to_anti+=1
        else:switch_to_aligned+=1
        leaf_min=amplitude[left:right+1].min()
        parent_min=pamplitude[left:right+1].min()
        leaf_ref=np.median(sliding_window_view(amplitude,length).min(axis=1))
        parent_ref=np.median(sliding_window_view(pamplitude,length).min(axis=1))
        events.append(dict(**key,start_block=int(left),end_block=int(right),to_state=int(state[right]),span=length,
                           leaf_min=leaf_min,parent_min=parent_min,leaf_ref=leaf_ref,parent_ref=parent_ref,
                           leaf_ratio=leaf_min/leaf_ref,parent_ratio=parent_min/parent_ref))
    rows.append(dict(**key,aligned=np.mean(state==1),opposed=np.mean(state==-1),undecided=np.mean(state==0),
                     switches_to_anti=switch_to_anti,switches_to_aligned=switch_to_aligned))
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
                analyze(analytic(voltage[:,leaf],center),p,dict(**key,mode="measured",seed=-1))
                for seed in (0,1):
                    y=np.fromfile(track(raw/f"{net}-{index}-{rep}-{leaf}-{seed}.bin"),dtype=np.float64)
                    for mode,v in (("raw",y),("zero_phase",sosfiltfilt(sos,y))):
                        analyze(analytic(v,center),p,dict(**key,mode=mode,seed=seed))
assert len(rows)==4200
for name,records in (("metrics",rows),("events",events)):
    with (out/f"{name}.csv").open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0]);writer.writeheader();writer.writerows(records)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
