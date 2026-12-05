"""Measure alternation in successive peaks and intervals."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfilt,sosfilt_zi,sosfiltfilt,find_peaks
from src.evaluate import load
from src.topology import unique
from src.inspect_data import digest
out=Path("results/IPD-88-cycle-alternation")
out.mkdir(exist_ok=False)
sos=butter(3,1500,fs=30000,output="sos")
rows,inputs=[],{}
def corr(x,lag):
    a,b=x[:-lag],x[lag:]
    if min(a.std(),b.std())<1e-12:return np.nan
    return np.corrcoef(a,b)[0,1]
def summarize(y,kind,net,index,rep,mode):
    for ch in range(y.shape[1]):
        v=y[:,ch]
        p=900+np.argmax(abs(np.fft.rfft(v-v.mean()))[900:1401])
        peaks,_=find_peaks(v,distance=int(.6*30000/p),prominence=.2*v.std())
        peaks=peaks[(peaks>=3000)&(peaks<27000)]
        assert len(peaks)>10
        heights=v[peaks];intervals=np.diff(peaks)/30000
        rows.append(dict(kind=kind,network=net,index=index,repeat=rep,mode=mode,channel=ch,
                         count=len(peaks),peak_frequency=p,median_period=np.median(intervals),
                         period_cv=intervals.std()/intervals.mean(),
                         amp_lag1=corr(heights,1),amp_lag2=corr(heights,2),
                         interval_lag1=corr(intervals,1),interval_lag2=corr(intervals,2)))
for n in range(11,21):
    net=f"R{n}"
    for index,sim in ((0,0),(5,1),(20,2),(95,8)):
        for rep in (1,3):
            path=unique(Path("data/raw/ipd69")/net,f"ST_{index}_{rep}.dat")
            inputs[str(path)]=digest(path)
            summarize(load(path),"measured",net,index,rep,"raw")
            path=Path("data/raw/ipd72")/f"{net}-{sim}-{rep}.bin"
            inputs[str(path)]=digest(path)
            y=np.fromfile(path,dtype=np.float64).reshape(30000,28)
            for mode,v in (("raw",y),("forward",sosfilt(sos,y,axis=0,zi=sosfilt_zi(sos)[:,:,None]*y[0][None,None,:])[0]),
                           ("zero_phase",sosfiltfilt(sos,y,axis=0))):
                summarize(v,"simulated",net,index,rep,mode)
assert len(rows)==8960
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
