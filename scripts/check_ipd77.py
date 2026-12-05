"""Test sampled y-only eliminated equations with inactive-branch gates."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import savgol_filter
from scipy.ndimage import maximum_filter1d
from src.explanation import ranks
from src.inspect_data import digest

out=Path("results/IPD-77-eliminated-equation")
out.mkdir(exist_ok=False)
source=Path("results/IPD-72-nominal-network")
raw=Path("data/raw/ipd75")
expected=json.loads(Path("results/IPD-75-full-state/inputs.json").read_text())
rows,inputs=[],{}
dt=1/30000
a,b,d,p=500*dt,200*(5000000.*10000/(58000.*100000)-1)*dt,10000*dt,50e6*dt**2
threshold=.7+(.7+9)*10000/68000
def design(state,window,degree):
    x,y=state[:,:,0],state[:,:,1]
    y1,y2,y3=(savgol_filter(y,window,degree,deriv=i,axis=0) for i in (1,2,3))
    left=y3+(a-b+d)*y2+(p-a*b+d*(a-b))*y1+d*(p-a*b)*y
    right=y2+(a+d)*y1+a*d*y
    proxy=(y1-b*y)/(10000*dt)
    gates={"all":np.ones_like(y,dtype=bool),
           "oracle":maximum_filter1d(x,window,axis=0)<threshold,
           "proxy":maximum_filter1d(proxy,window,axis=0)<threshold}
    return right,left,gates
for n in range(11,21):
    net=f"R{n}"
    for index,k in ((1,.05),(2,.10),(6,.50),(8,1.)):
        states=[]
        for repeat in (1,3):
            path=raw/f"{net}-{index}-{repeat}.bin"
            inputs[str(path)]=digest(path)
            assert inputs[str(path)]==expected[str(path)]
            states.append(np.fromfile(path,dtype=np.float64).reshape(30000,28,3))
        for window,degree in ((9,6),(13,8)):
            a_train,b_train,g_train=design(states[0],window,degree)
            a_test,b_test,g_test=design(states[1],window,degree)
            training=np.arange(12510,17510)
            test=np.arange(window//2,30000-window//2)
            for gate in ("all","oracle","proxy"):
                coef=np.zeros((28,28))
                ranks_fit,counts,errors=[],[],[]
                for channel in range(28):
                    t=training[g_train[gate][training,channel]]
                    v=test[g_test[gate][test,channel]]
                    beta,_,rank,_=np.linalg.lstsq(a_train[t],b_train[t,channel],rcond=None)
                    coef[:,channel]=beta/dt
                    ranks_fit.append(rank);counts.append(len(t))
                    errors.append(np.linalg.norm(a_test[v]@beta-b_test[v,channel])/max(np.linalg.norm(b_test[v,channel]),1e-15))
                q=(coef+coef.T)/2;np.fill_diagonal(q,0)
                truth=np.loadtxt(source/f"{net}-adjacency.txt")
                target=2000*k*(truth-np.diag(truth.sum(axis=1)))
                local=ranks(q,truth)
                np.savez_compressed(out/f"{net}-{index}-{window}-{gate}.npz",coefficients=coef,scores=q,ranks=local)
                rows.append(dict(network=net,index=index,K=k,window=window,gate=gate,D=local.mean(),
                                 rank_mean=np.mean(ranks_fit),coverage=np.mean(counts)/len(training),
                                 coefficient_error=np.linalg.norm(coef-target)/np.linalg.norm(target),
                                 test_error=np.mean(errors)))
assert len(rows)==240
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
