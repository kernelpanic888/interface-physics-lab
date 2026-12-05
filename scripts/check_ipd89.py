"""Compare intrinsic resistance sensitivity with measured zero-index alternation."""
import csv
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfilt,sosfilt_zi,sosfiltfilt,find_peaks
out=Path("results/IPD-89-resistance-sweep")
sos=butter(3,1500,fs=30000,output="sos")
rows=[]
def corr(x,lag):
    a,b=x[:-lag],x[lag:]
    return np.corrcoef(a,b)[0,1] if min(a.std(),b.std())>1e-12 else np.nan
for path in sorted(out.glob("rc*.bin")):
    q,seed=path.stem[2:].split("-")
    raw=np.fromfile(path,dtype=np.float64)
    if len(raw)!=90000:continue
    y=raw.reshape(30000,3)
    np.savez_compressed(path.with_suffix(".npz"),voltage=y)
    v=y[:,1]
    for mode,x in (("raw",v),("forward",sosfilt(sos,v,zi=sosfilt_zi(sos)*v[0])[0]),("zero_phase",sosfiltfilt(sos,v))):
        peak=900+np.argmax(abs(np.fft.rfft(x-x.mean()))[900:1401])
        peaks,_=find_peaks(x,distance=int(.6*30000/peak),prominence=.2*x.std())
        peaks=peaks[(peaks>=3000)&(peaks<27000)]
        heights=x[peaks];period=np.diff(peaks)
        rows.append(dict(RC_kohm=int(q)/4,seed=int(seed),mode=mode,frequency=peak,rms=x.std(),
                         amp_lag1=corr(heights,1),amp_lag2=corr(heights,2),
                         period_cv=period.std()/period.mean()))
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
