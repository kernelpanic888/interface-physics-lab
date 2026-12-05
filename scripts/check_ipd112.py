"""Choose the nominal forced response using a prefix and evaluate a separate suffix."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert,butter,sosfiltfilt
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
source=Path("results/IPD-111-parent-drive")
out=Path("results/IPD-112-branch-selection")
out.mkdir(exist_ok=False)
raw=Path("data/raw/ipd111")
cal=json.loads((source/"calibration.json").read_text())
target=json.loads(Path("results/IPD-80-zero-calibration/calibration.json").read_text())["target_mean"]
sos=butter(3,1500,fs=30000,output="sos")
rows,inputs=[],{}
def track(path):
    inputs[str(path)]=digest(path);return path
def phasor(y,center):
    f=np.fft.rfftfreq(len(y),1/30000)
    band=np.fft.irfft(np.fft.rfft(y)*(abs(f-center)<=10),n=len(y))
    return np.exp(1j*np.angle(hilbert(band))[600:-600])
segments=(slice(6000,12000),slice(15000,27000))
for n in range(1,21):
    net=f"R{n}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    cfg=cal[net]
    for index in (5,20,95):
        for rep in (1,3):
            root=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd09")
            voltage=(load(track(unique(root/net,f"ST_{index}_{rep}.dat")))-cfg["mean"])*cfg["gain"]+target
            for leaf in np.flatnonzero(truth.sum(1)==1):
                parent,=np.flatnonzero(truth[leaf])
                drive=voltage[:,parent]
                prefix=drive[segments[0]]
                f=np.fft.rfftfreq(len(prefix),1/30000)
                possible=np.flatnonzero((f>=1150)&(f<=1180))
                center=f[possible[np.argmax(abs(np.fft.rfft(prefix))[possible])]]/2
                p=[phasor(drive[s],center) for s in segments]
                rel=lambda y:np.array([np.mean(phasor(y[s],center)*q.conj()) for s,q in zip(segments,p)])
                observed=rel(voltage[:,leaf])
                samples=[]
                for seed in (0,1):
                    path=track(raw/f"{net}-{index}-{rep}-{leaf}-{seed}.bin")
                    samples.append(np.fromfile(path,dtype=np.float64))
                for mode in ("raw","zero_phase"):
                    predicted=[]
                    for y in samples:
                        if mode=="raw":predicted.append(rel(y))
                        else:predicted.append(np.array([np.mean(phasor(sosfiltfilt(sos,y[s]),center)*q.conj()) for s,q in zip(segments,p)]))
                    predicted=np.array(predicted)
                    selected=int(np.argmin(abs(predicted[:,0]-observed[0])))
                    correct=(predicted[:,1].real<0)==(observed[1].real<0)
                    rows.append(dict(network=net,index=index,repeat=rep,leaf=int(leaf),parent=int(parent),mode=mode,
                                     measured_prefix=observed[0].real,measured_suffix=observed[1].real,
                                     seed0_prefix=predicted[0,0].real,seed1_prefix=predicted[1,0].real,
                                     seed0_suffix=predicted[0,1].real,seed1_suffix=predicted[1,1].real,
                                     selected=selected,selected_correct=bool(correct[selected]),
                                     expected_random=correct.mean(),oracle=bool(correct.any()),
                                     persistence=(observed[0].real<0)==(observed[1].real<0),
                                     seed_disagree=(predicted[0,1].real<0)!=(predicted[1,1].real<0)))
assert len(rows)==1680
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
