"""Transfer the nominal eliminated physical equation without parameter fitting."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import savgol_filter
from scipy.ndimage import maximum_filter1d
from src.evaluate import load
from src.explanation import ranks
from src.inspect_data import digest
from src.topology import decode_topology,unique

out=Path("results/IPD-78-real-transfer")
out.mkdir(exist_ok=False)
rows,inputs=[],{}
dt=1/30000
a,b,d,p=500*dt,200*(5000000.*10000/(58000.*100000)-1)*dt,10000*dt,50e6*dt**2
threshold=.7+(.7+9)*10000/68000
def design(y,window,degree):
    y1,y2,y3=(savgol_filter(y,window,degree,deriv=i,axis=0) for i in (1,2,3))
    left=y3+(a-b+d)*y2+(p-a*b+d*(a-b))*y1+d*(p-a*b)*y
    right=y2+(a+d)*y1+a*d*y
    proxy=(y1-b*y)/(10000*dt)
    return right,left,{"all":np.ones_like(y,dtype=bool),
                       "proxy":maximum_filter1d(proxy,window,axis=0)<threshold}
refs={}
for repeat,folder in ((2,"IPD-51-1-to-2"),(3,"IPD-44-residual-features")):
    for r in csv.DictReader((Path("results")/folder/"metrics.csv").open()):
        if r["condition"]=="baseline":
            refs[r["network"],int(r["index"]),repeat]=float(r["D"])
for n in range(11,21):
    net=f"R{n}"
    graph=unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat")
    inputs[str(graph)]=digest(graph)
    for index in (5,20,95):
        voltage=[]
        for repeat in (1,2,3):
            path=unique(Path("data/raw/ipd51" if repeat==2 else "data/raw/ipd09")/net,f"ST_{index}_{repeat}.dat")
            inputs[str(path)]=digest(path)
            voltage.append(load(path))
        for window,degree in ((9,6),(13,8)):
            designs=[design(v,window,degree) for v in voltage]
            a_train,b_train,g_train=designs[0]
            training=np.arange(12510,17510)
            test=np.arange(window//2,30000-window//2)
            for gate in ("all","proxy"):
                coef=np.zeros((28,28))
                ranks_fit,counts=[],[]
                for channel in range(28):
                    t=training[g_train[gate][training,channel]]
                    beta,_,rank,_=np.linalg.lstsq(a_train[t],b_train[t,channel],rcond=None)
                    coef[:,channel]=beta/dt
                    ranks_fit.append(rank);counts.append(len(t))
                q=(coef+coef.T)/2;np.fill_diagonal(q,0)
                truth,_=decode_topology(np.loadtxt(graph))
                local=ranks(q,truth)
                np.savez_compressed(out/f"{net}-{index}-{window}-{gate}.npz",coefficients=coef,scores=q,ranks=local)
                for repeat,(a_test,b_test,g_test) in enumerate(designs[1:],2):
                    errors=[]
                    for channel in range(28):
                        v=test[g_test[gate][test,channel]]
                        errors.append(np.linalg.norm(a_test[v]@(coef[:,channel]*dt)-b_test[v,channel])/max(np.linalg.norm(b_test[v,channel]),1e-15))
                    rows.append(dict(network=net,index=index,repeat=repeat,window=window,gate=gate,D=local.mean(),
                                     baseline_D=refs[net,index,repeat],rank_mean=np.mean(ranks_fit),
                                     coverage=np.mean(counts)/len(training),test_error=np.mean(errors),
                                     edge_mean=np.mean(q[truth!=0])))
assert len(rows)==240
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
