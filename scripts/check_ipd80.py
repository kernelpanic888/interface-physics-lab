"""Transfer zero-index calibrated physical model."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import savgol_filter
from scipy.ndimage import maximum_filter1d
from src.evaluate import load
from src.explanation import ranks
from src.inspect_data import digest
from src.topology import decode_topology,unique

out=Path("results/IPD-80-zero-calibration")
out.mkdir(exist_ok=False)
rows,inputs=[],{}
dt=1/30000
threshold=.7+(.7+9)*10000/68000
def design(y,window,degree,delta_t):
    a,b,d,p=500*delta_t,200*(5000000.*10000/(58000.*100000)-1)*delta_t,10000*delta_t,50e6*delta_t**2
    y1,y2,y3=(savgol_filter(y,window,degree,deriv=i,axis=0) for i in (1,2,3))
    left=y3+(a-b+d)*y2+(p-a*b+d*(a-b))*y1+d*(p-a*b)*y
    right=y2+(a+d)*y1+a*d*y
    proxy=(y1-b*y)/(10000*delta_t)
    return right,left,maximum_filter1d(proxy,window,axis=0)<threshold

def peak(y):
    return 900+np.argmax(abs(np.fft.rfft(y-y.mean(axis=0),axis=0))[900:1401],axis=0)

sim_stats=[]
for n in range(11,21):
    for rep in (1,3):
        path=Path("data/raw/ipd72")/f"R{n}-0-{rep}.bin"
        inputs[str(path)]=digest(path)
        voltage=np.fromfile(path,dtype=np.float64).reshape(30000,28)
        sim_stats.extend(zip(voltage.mean(axis=0),voltage.std(axis=0),peak(voltage)))
target_mean,target_rms,target_peak=np.median(sim_stats,axis=0)
calibrations={}
refs={}
for repeat,folder in ((2,"IPD-51-1-to-2"),(3,"IPD-44-residual-features")):
    for r in csv.DictReader((Path("results")/folder/"metrics.csv").open()):
        if r["condition"]=="baseline":
            refs[r["network"],int(r["index"]),repeat]=float(r["D"])
for n in range(11,21):
    net=f"R{n}"
    graph=unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat")
    inputs[str(graph)]=digest(graph)
    zero=unique(Path("data/raw/ipd69")/net,"ST_0_1.dat")
    inputs[str(zero)]=digest(zero)
    calibration=load(zero)
    mean=calibration.mean(axis=0)
    gain=target_rms/calibration.std(axis=0)
    time_ratio=np.median(peak(calibration))/target_peak
    calibrations[net]={"mean":mean.tolist(),"gain":gain.tolist(),"time_ratio":time_ratio}
    for index in (5,20,95):
        voltage=[]
        for repeat in (1,2,3):
            path=unique(Path("data/raw/ipd51" if repeat==2 else "data/raw/ipd09")/net,f"ST_{index}_{repeat}.dat")
            inputs[str(path)]=digest(path)
            voltage.append(load(path))
        training=np.arange(12510,17510)
        for window,degree in ((9,6),(13,8)):
            test=np.arange(window//2,30000-window//2)
            for polarity in (-1,1):
                corrected=[polarity*(v-mean)*gain+target_mean for v in voltage]
                for time_corrected in (False,True):
                    delta_t=dt*time_ratio if time_corrected else dt
                    designs=[design(v,window,degree,delta_t) for v in corrected]
                    a_train,b_train,g_train=designs[0]
                    coef=np.zeros((28,28))
                    ranks_fit,counts=[],[]
                    for channel in range(28):
                        t=training[g_train[training,channel]]
                        beta,_,rank,_=np.linalg.lstsq(a_train[t],b_train[t,channel],rcond=None)
                        coef[:,channel]=beta/delta_t
                        ranks_fit.append(rank);counts.append(len(t))
                    q=(coef+coef.T)/2;np.fill_diagonal(q,0)
                    truth,_=decode_topology(np.loadtxt(graph))
                    local=ranks(q,truth)
                    label=f"{net}-{index}-{window}-{polarity}-{int(time_corrected)}"
                    np.savez_compressed(out/f"{label}.npz",coefficients=coef,scores=q,ranks=local)
                    for repeat,(a_test,b_test,g_test) in enumerate(designs[1:],2):
                        errors=[]
                        for channel in range(28):
                            v=test[g_test[test,channel]]
                            errors.append(np.linalg.norm(a_test[v]@(coef[:,channel]*delta_t)-b_test[v,channel])/max(np.linalg.norm(b_test[v,channel]),1e-15))
                        rows.append(dict(network=net,index=index,repeat=repeat,window=window,
                                         polarity=polarity,time_corrected=int(time_corrected),D=local.mean(),
                                         baseline_D=refs[net,index,repeat],rank_mean=np.mean(ranks_fit),
                                         coverage=np.mean(counts)/len(training),test_error=np.mean(errors),
                                         edge_mean=np.mean(q[truth!=0])))
assert len(rows)==480
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
(out/"calibration.json").write_text(json.dumps({"target_mean":target_mean,"target_rms":target_rms,"target_peak":target_peak,"networks":calibrations},indent=2)+"\n")
