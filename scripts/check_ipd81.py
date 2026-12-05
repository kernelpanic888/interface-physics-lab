"""Fit an uncoupled differential relation and validate on other recordings."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import savgol_filter
from scipy.ndimage import maximum_filter1d
from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique

out=Path("results/IPD-81-intrinsic-fit")
out.mkdir(exist_ok=False)
cal=json.loads(Path("results/IPD-80-zero-calibration/calibration.json").read_text())
rows,inputs=[],{}
threshold=.7+(.7+9)*10000/68000

def design(y,w,deg,dt):
    a,b,d,p=500*dt,200*(5000000.*10000/(58000.*100000)-1)*dt,10000*dt,50e6*dt**2
    y1,y2,y3=(savgol_filter(y,w,deg,deriv=i,axis=0) for i in (1,2,3))
    proxy=(y1-b*y)/(10000*dt)
    gate=maximum_filter1d(proxy,w,axis=0)<threshold
    features=np.stack((y2,y1,y),axis=-1)
    nominal=-np.array([a-b+d,p-a*b+d*(a-b),d*(p-a*b)])
    return features,y3,gate,nominal

for n in range(11,21):
    net=f"R{n}"
    for kind in ("measured","simulated"):
        records=[]
        repeats=(1,2,3) if kind=="measured" else (1,3)
        dt=1/30000
        for r in repeats:
            if kind=="measured":
                path=unique(Path("data/raw/ipd69")/net,f"ST_0_{r}.dat")
                cfg=cal["networks"][net]
                y=(load(path)-cfg["mean"])*cfg["gain"]+cal["target_mean"]
                dt=cfg["time_ratio"]/30000
            else:
                path=Path("data/raw/ipd72")/f"{net}-0-{r}.bin"
                y=np.fromfile(path,dtype=np.float64).reshape(30000,28)
            inputs[str(path)]=digest(path)
            records.append(y)
        for window,degree in ((9,6),(13,8)):
            designs=[design(y,window,degree,dt) for y in records]
            features,target,gate,nominal=designs[0]
            train=np.arange(12510,17510)
            # Equal per-channel weight despite gate counts.
            xs,ys=[],[]
            channel_coefs=[]
            channel_conditions=[]
            for ch in range(28):
                t=train[gate[train,ch]]
                x,y=features[t,ch],target[t,ch]
                beta,_,rank,singular=np.linalg.lstsq(x,y,rcond=None)
                assert rank==3 and len(t)>3
                channel_coefs.append(beta)
                channel_conditions.append(singular[0]/singular[-1])
                xs.append(x/np.sqrt(len(t)));ys.append(y/np.sqrt(len(t)))
            shared,_,rank,singular=np.linalg.lstsq(np.concatenate(xs),np.concatenate(ys),rcond=None)
            assert rank==3
            for name,coef in (("nominal",np.broadcast_to(nominal,(28,3))),
                              ("shared",np.broadcast_to(shared,(28,3))),("channel",np.array(channel_coefs))):
                roots=np.array([np.roots([1,*(-v)]) for v in coef])/dt
                for repeat,(x,y,mask,_) in zip(repeats,designs):
                    t=train if repeat==1 else np.arange(window//2,30000-window//2)
                    for ch in range(28):
                        v=t[mask[t,ch]]
                        rel=np.linalg.norm(x[v,ch]@coef[ch]-y[v,ch])/np.linalg.norm(y[v,ch])
                        root=roots[ch]
                        real=sorted(root,key=lambda x:abs(x.imag))[0]
                        rows.append(dict(network=net,kind=kind,window=window,repeat=repeat,channel=ch,
                                         fit=name,error=rel,coverage=len(v)/len(t),
                                         c2=coef[ch,0],c1=coef[ch,1],c0=coef[ch,2],
                                         condition=channel_conditions[ch] if name=="channel" else singular[0]/singular[-1],
                                         real_root=real.real,real_root_imag=real.imag,
                                         max_real=np.max(root.real)))
assert len(rows)==8400
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
