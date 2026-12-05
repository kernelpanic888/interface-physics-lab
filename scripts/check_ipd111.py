"""Replay measured parent voltage into a nominal degree-one oscillator."""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.signal import hilbert,butter,sosfilt,sosfilt_zi,sosfiltfilt,find_peaks
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path("results/IPD-111-parent-drive")
out.mkdir(exist_ok=False)
raw=Path("data/raw/ipd111")
raw.mkdir(exist_ok=False)
exe=raw/"circuit"
subprocess.run(["c++","-O3","-std=c++17","scripts/circuit_ipd111.cpp","-o",str(exe)],check=True)
calpath=Path("results/IPD-80-zero-calibration/calibration.json")
cal=json.loads(calpath.read_text())
orbpath=Path("results/IPD-103-refined-branch/orbits.json")
orbit=np.array(next(r["initial"] for r in json.loads(orbpath.read_text()) if r["K"]==.435)).reshape(2,3)
inputs={str(calpath):digest(calpath),str(orbpath):digest(orbpath)}
sos=butter(3,1500,fs=30000,output="sos")
for i,v in enumerate(orbit):
    np.savetxt(out/f"initial-{i}.txt",v,fmt="%.17g")
archive_manifest=json.loads(Path("data/raw/ipd90/inventory.json").read_text())
def track(path):
    inputs[str(path)]=digest(path);return path
def peak(y):
    return 900+np.argmax(abs(np.fft.rfft(y-y.mean(axis=0),axis=0))[900:1401],axis=0)
def phasor(y,center,width):
    spec=np.fft.rfft(y)
    band=np.fft.irfft(spec*(abs(np.arange(len(spec))-center)<=width),n=30000)
    return np.exp(1j*np.angle(hilbert(band))[6000:27000])
def corr(x,lag):
    a,b=x[:-lag],x[lag:]
    return np.corrcoef(a,b)[0,1] if min(a.std(),b.std())>1e-12 else np.nan
def metrics(y,p,core):
    h=phasor(y,core/2,10)
    c=phasor(y,core,20)
    pk,_=find_peaks(y,distance=int(.6*30000/core),prominence=.2*y.std())
    pk=pk[(pk>=6000)&(pk<27000)]
    return dict(half_cosine=np.mean((h*p[0].conj()).real),core_cosine=np.mean((c*p[1].conj()).real),
                amp_lag1=corr(y[pk],1),amp_lag2=corr(y[pk],2),rms=y[6000:27000].std())
rows,calibrations=[],{}
for n in range(1,21):
    net=f"R{n}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    if n<=10:
        metadata=archive_manifest[net]
        archive=Path(metadata["path"])
        assert digest(archive)==metadata["sha256"]
        destination=raw/net
        subprocess.run(["7zz","x",str(archive),f"-o{destination}","-ir!ST_0_1.dat"],check=True,capture_output=True)
        zero=load(track(unique(destination,"ST_0_1.dat")))
        cfg={"mean":zero.mean(axis=0).tolist(),"gain":(cal["target_rms"]/zero.std(axis=0)).tolist(),
             "time_ratio":float(np.median(peak(zero))/cal["target_peak"])}
    else:cfg=cal["networks"][net]
    calibrations[net]=cfg
    leaves=np.flatnonzero(truth.sum(axis=1)==1)
    for index in (5,20,95):
        for repeat in (1,3):
            root=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd09")
            voltage=load(track(unique(root/net,f"ST_{index}_{repeat}.dat")))
            corrected=(voltage-cfg["mean"])*cfg["gain"]+cal["target_mean"]
            for leaf in leaves:
                parent,=np.flatnonzero(truth[leaf])
                drive=corrected[:,parent]
                core=1150+np.argmax(abs(np.fft.rfft(voltage[:,parent]))[1150:1181])
                p=(phasor(drive,core/2,10),phasor(drive,core,20))
                measured=corrected[:,leaf]
                key=dict(network=net,index=index,repeat=repeat,leaf=int(leaf),parent=int(parent))
                rows.append(dict(**key,seed=-1,mode="measured",**metrics(measured,p,core)))
                path=raw/f"{net}-{index}-{repeat}-{leaf}-drive.bin"
                drive.tofile(path)
                for seed in (0,1):
                    dest=raw/f"{net}-{index}-{repeat}-{leaf}-{seed}.bin"
                    subprocess.run([str(exe),str(path),str(out/f"initial-{seed}.txt"),str(dest),
                                    str(index/100),str(cfg["time_ratio"]),"8"],check=True)
                    inputs[str(dest)]=digest(dest)
                    y=np.fromfile(dest,dtype=np.float64)
                    assert y.shape==(30000,)
                    for mode,signal in (("raw",y),("forward",sosfilt(sos,y,zi=sosfilt_zi(sos)*y[0])[0]),
                                        ("zero_phase",sosfiltfilt(sos,y))):
                        rows.append(dict(**key,seed=seed,mode=mode,**metrics(signal,p,core)))
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
(out/"calibration.json").write_text(json.dumps(calibrations,indent=2)+"\n")
