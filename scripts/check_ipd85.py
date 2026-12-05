"""Test inverse acquisition responses on nominal and measured uncoupled recordings."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfilt,sosfilt_zi,sosfiltfilt,sosfreqz,savgol_filter
from scipy.interpolate import CubicSpline
from scipy.ndimage import correlate1d,maximum_filter1d
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from src.evaluate import load
from src.topology import unique
from src.inspect_data import digest

out=Path("results/IPD-85-inverse-filter")
out.mkdir(exist_ok=False)
cal=json.loads(Path("results/IPD-80-zero-calibration/calibration.json").read_text())
sos=butter(3,1500,fs=30000,output="sos")
_,H=sosfreqz(sos,worN=np.fft.rfftfreq(30000,1/30000),fs=30000)
responses={"forward":H,"zero_phase":abs(H)**2}
lambdas=(1e-2,1e-4,1e-6)
threshold=.7+(.7+9)*10000/68000
rows,inputs=[],{}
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


def invert(y,response,lam):
    return np.fft.irfft(np.fft.rfft(y,axis=0)*(response.conj()/(abs(response)**2+lam))[:,None],n=len(y),axis=0)

def metrics(y,dt,window):
    a,b,d,p=500*dt,200*(5000000.*10000/(58000.*100000)-1)*dt,10000*dt,50e6*dt**2
    proxy=(savgol_filter(y,9,6,deriv=1,axis=0)-b*y)/(10000*dt)
    y0,y1,y2,y3=(correlate1d(y,k,axis=0) for k in kernels(window))
    left=y3+(a-b+d)*y2+(p-a*b+d*(a-b))*y1+d*(p-a*b)*y0
    gate=maximum_filter1d(proxy,window,axis=0)<threshold
    interior=np.s_[3000:-3000]
    x=left[interior];target=y3[interior];mask=gate[interior]
    count=mask.sum(axis=0)
    error=np.sqrt(np.sum((x*mask)**2,axis=0)/np.maximum(np.sum((target*mask)**2,axis=0),1e-30))
    error[count==0]=np.nan
    return count/len(x),error

def add_rows(kind,net,repeat,mode,lam,y,dt,truth=None):
    if truth is not None:
        reference=truth[3000:-3000]
        err=np.linalg.norm(y[3000:-3000]-reference,axis=0)/np.linalg.norm(reference,axis=0)
    else:
        err=np.full(28,np.nan)
    for width in (9,17):
        coverage,error=metrics(y,dt,width)
        for ch in range(28):
            rows.append(dict(kind=kind,network=net,repeat=repeat,mode=mode,lambda_=lam,
                             window=width,channel=ch,rms=y[3000:-3000,ch].std(),
                             recovery_error=err[ch],coverage=coverage[ch],equation_error=error[ch]))

for n in range(11,21):
    net=f"R{n}"
    for rep in (1,3):
        path=Path("data/raw/ipd72")/f"{net}-0-{rep}.bin"
        inputs[str(path)]=digest(path)
        y=np.fromfile(path,dtype=np.float64).reshape(30000,28)
        add_rows("simulation",net,rep,"raw",0,y,1/30000,y)
        for mode,H in responses.items():
            filtered=(sosfilt(sos,y,axis=0,zi=sosfilt_zi(sos)[:,:,None]*y[0][None,None,:])[0]
                      if mode=="forward" else sosfiltfilt(sos,y,axis=0))
            add_rows("simulation",net,rep,mode,0,filtered,1/30000,y)
            for lam in lambdas:
                add_rows("simulation",net,rep,mode,lam,invert(filtered,H,lam),1/30000,y)
    recorded=[]
    for rep in (1,2,3):
        path=unique(Path("data/raw/ipd69")/net,f"ST_0_{rep}.dat")
        inputs[str(path)]=digest(path);recorded.append(load(path))
    dt=cal["networks"][net]["time_ratio"]/30000
    for mode,H,lam in [("raw",None,0)]+[(mode,H,lam) for mode,H in responses.items() for lam in lambdas]:
        recovered=recorded if H is None else [invert(y,H,lam) for y in recorded]
        reference=recovered[0][3000:-3000]
        mean=reference.mean(axis=0);gain=cal["target_rms"]/reference.std(axis=0)
        for rep,y in enumerate(recovered,1):
            calibrated=(y-mean)*gain+cal["target_mean"]
            add_rows("measured",net,rep,mode,lam,calibrated,dt)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
