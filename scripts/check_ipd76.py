"""Infer the coupling matrix from sampled state without graph input."""
import csv,json
from pathlib import Path
import numpy as np
from src.explanation import ranks
from src.inspect_data import digest

out=Path("results/IPD-76-dynamical-regression")
out.mkdir(exist_ok=False)
source=Path("results/IPD-72-nominal-network")
raw=Path("data/raw/ipd75")
expected=json.loads(Path("results/IPD-75-full-state/inputs.json").read_text())
rows,inputs=[],{}
dt=1/30000
def design(state,method,t):
    x,y=state[:,:,0],state[:,:,1]
    intrinsic=10000*x+200*(5000000.*10000/(58000.*100000)-1)*y
    if method=="center2":
        return y[t],(y[t+1]-y[t-1])/(2*dt)-intrinsic[t]
    if method=="center4":
        return y[t],(y[t-2]-8*y[t-1]+8*y[t+1]-y[t+2])/(12*dt)-intrinsic[t]
    return (y[t-1]+4*y[t]+y[t+1])/6,(y[t+1]-y[t-1])/(2*dt)-(intrinsic[t-1]+4*intrinsic[t]+intrinsic[t+1])/6
for n in range(11,21):
    net=f"R{n}"
    for index,k in ((1,.05),(2,.10),(6,.50),(8,1.)):
        states=[]
        for repeat in (1,3):
            path=raw/f"{net}-{index}-{repeat}.bin"
            inputs[str(path)]=digest(path)
            assert inputs[str(path)]==expected[str(path)]
            states.append(np.fromfile(path,dtype=np.float64).reshape(30000,28,3))
        for method in ("center2","center4","simpson"):
            a,b=design(states[0],method,np.arange(12510,17510))
            c,d=design(states[1],method,np.arange(2,29998))
            coef,_,rank,singular=np.linalg.lstsq(a,b,rcond=None)
            q=(coef+coef.T)/2
            np.fill_diagonal(q,0)
            # Graph is used only after the coefficients have been estimated.
            truth=np.loadtxt(source/f"{net}-adjacency.txt")
            target=2000*k*(truth-np.diag(truth.sum(axis=1)))
            local=ranks(q,truth)
            np.savez_compressed(out/f"{net}-{index}-{method}.npz",coefficients=coef,scores=q,ranks=local,singular=singular)
            rows.append(dict(network=net,index=index,K=k,method=method,D=local.mean(),rank=rank,
                             condition=singular[0]/singular[-1],
                             coefficient_relative_error=np.linalg.norm(coef-target)/np.linalg.norm(target),
                             test_relative_error=np.linalg.norm(c@coef-d)/np.linalg.norm(d)))
assert len(rows)==120
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
