"""Test the documented low-pass acquisition model on retained simulations."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert,butter,sosfilt,sosfilt_zi,sosfiltfilt,savgol_filter
from scipy.interpolate import CubicSpline
from scipy.ndimage import correlate1d,maximum_filter1d
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest

source=Path("results/IPD-72-nominal-network")
raw=Path("data/raw/ipd72")
out=Path("results/IPD-84-acquisition-filter")
out.mkdir(exist_ok=False)
expected=json.loads((source/"inputs.json").read_text())
refs={(r["network"],int(r["index"])):float(r["D"]) for r in csv.DictReader((source/"metrics.csv").open())}
rows,phase_rows,inputs=[],[],{}
sos=butter(3,1500,fs=30000,output="sos")
dt=1/30000
a,b,d,p=500*dt,200*(5000000.*10000/(58000.*100000)-1)*dt,10000*dt,50e6*dt**2
threshold=.7+(.7+9)*10000/68000
def kernels(window):
    h=window//2
    samples=np.arange(-h,h+1,dtype=float)
    points,weights=leggauss(8)
    nodes=(samples[:-1,None]+.5+.5*points).ravel()
    quadrature=np.broadcast_to(weights*.5,(window-1,len(weights))).ravel()
    basis=CubicSpline(samples,np.eye(window),axis=0)(nodes)
    bump=Polynomial([1,0,-1/h**2])**4
    norm=quadrature@bump(nodes)
    result=np.array([(((-1)**j*bump.deriv(j)(nodes)*quadrature)@basis)/norm for j in range(4)])
    for j in range(4):
        for power in range(4):
            polynomial=Polynomial([0]*power+[1])
            reference=quadrature@(bump(nodes)*polynomial.deriv(j)(nodes))/norm
            np.testing.assert_allclose(result[j]@polynomial(samples),reference,atol=1e-10)
    return result

def phase_metrics(spectrum,center,width,edges,alternatives,weights):
    selected=abs(np.arange(len(spectrum))-center)<=width
    voltage=np.fft.irfft(spectrum*selected[:,None],n=30000,axis=0)
    phase=np.exp(1j*np.angle(hilbert(voltage,axis=0)[3000:-3000]))
    q=(phase.conj().T@phase/len(phase)).real
    return np.mean(abs(phase.mean(axis=1))),np.mean(abs((phase**2).mean(axis=1))),weights@(q[edges]-q[alternatives])
def write_csv(path,records):
    with path.open("w") as stream:
        w=csv.DictWriter(stream,fieldnames=records[0])
        w.writeheader()
        w.writerows(records)
from src.local_geometry import local_candidates
for n in range(11,21):
    net=f"R{n}"
    truth=np.loadtxt(source/f"{net}-adjacency.txt")
    _,candidates=local_candidates(truth)
    matches=[(e,q,1/len(ps)) for e,ps in candidates.items() for q in ps]
    edges,alternatives=(tuple(np.array([m[i] for m in matches]).T) for i in (0,1))
    weights=np.array([m[2] for m in matches]);weights/=weights.sum()
    for index,k in ((0,0.),(1,.05),(2,.10),(6,.50),(8,1.)):
        voltage=[]
        for repeat in (1,3):
            path=raw/f"{net}-{index}-{repeat}.bin"
            inputs[str(path)]=digest(path)
            assert inputs[str(path)]==expected[str(path)]
            voltage.append(np.fromfile(path,dtype=np.float64).reshape(30000,28))
        for mode in ("raw","forward","zero_phase"):
            signals=[]
            for repeat,v in zip((1,3),voltage):
                if mode=="forward":
                    signal=sosfilt(sos,v,axis=0,zi=sosfilt_zi(sos)[:,:,None]*v[0][None,None,:])[0]
                elif mode=="zero_phase":
                    signal=sosfiltfilt(sos,v,axis=0)
                else:
                    signal=v
                signals.append(signal)
                centered=signal-signal.mean(axis=0)
                rms=centered.std(axis=0)
                power=np.sum(abs(np.fft.rfft(signal,axis=0))**2,axis=1)
                peak=900+np.argmax(power[900:1401]); spec=np.fft.rfft(signal,axis=0)
                h=phase_metrics(spec,peak/2,10,edges,alternatives,weights)
                result=dict(network=net,index=index,K=k,repeat=repeat,mode=mode,core_peak=peak,
                            rms=np.median(rms),mean=np.median(signal.mean(axis=0)),
                            skew=np.median(np.mean((centered/rms)**3,axis=0)),
                            half_margin=h[2],half_moment2=h[1])
                if index==0:
                    proxy=(savgol_filter(signal,9,6,deriv=1,axis=0)-b*signal)/(10000*dt)
                    for window in (9,17):
                        y0,y1,y2,y3=(correlate1d(signal,kernel,axis=0) for kernel in kernels(window))
                        left=y3+(a-b+d)*y2+(p-a*b+d*(a-b))*y1+d*(p-a*b)*y0
                        gate=maximum_filter1d(proxy,window,axis=0)<threshold
                        gate[:window//2]=False;gate[-window//2:]=False
                        values=[np.linalg.norm(left[gate[:,ch],ch])/np.linalg.norm(y3[gate[:,ch],ch]) for ch in range(28)]
                        result[f"weak_error_{window}"]=np.median(values)
                        result[f"coverage_{window}"]=np.median(gate.mean(axis=0))
                phase_rows.append(result)
            q,mse=fit_scores(*temporal_design(*signals),[.01],gram=True)
            local=ranks(q[0],truth)
            if mode=="raw":assert local.mean()==refs[net,index]
            np.savez_compressed(out/f"{net}-{index}-{mode}.npz",scores=q,mse=mse,ranks=local)
            rows.append(dict(network=net,index=index,K=k,mode=mode,D=local.mean()))
    print(net,flush=True)
assert len(rows)==150
write_csv(out/"metrics.csv",rows)
write_csv(out/"phase.csv",phase_rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
