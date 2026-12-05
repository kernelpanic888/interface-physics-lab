"""Resolve the numerical floor of the direct perturbation test."""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from src.inspect_data import digest
out=Path("results/IPD-105-refined-perturbation")
out.mkdir(exist_ok=False)
source=Path("results/IPD-103-refined-branch/orbits.json")
orbits=json.loads(source.read_text())
exe=out/"circuit"
subprocess.run(["c++","-O3","-std=c++17","scripts/circuit_ipd104.cpp","-o",str(exe)],check=True)
threshold=.7+(.7+9.)*10000/68000
b=200*(5000000.*10000/(58000.*100000)-1)
def rhs(t,v,k):
    x,y,z=v.reshape(2,3).T
    return np.column_stack((-500*(x+10*y+20*z),10000*x+b*y+2000*k*(y[::-1]-y),
                            10000*(15*np.maximum(0,x-threshold)-z))).ravel()
def crossing(t,v):return v[1]
crossing.direction=1
rows=[]
for k in (.433,.434,.435,.436):
    rec=next(x for x in orbits if x["K"]==k)
    initial=np.array(rec["initial"]);period=2*rec["half_period_seconds"]
    sol=solve_ivp(lambda t,v:rhs(t,v,k),(0,period),initial,rtol=1e-11,atol=1e-13,
                  max_step=2e-7,events=crossing,dense_output=True)
    internal=sol.t_events[0];internal=internal[(internal>1e-7)&(internal<period-1e-7)]
    assert len(internal)==1
    reference=np.stack((initial,sol.sol(internal[0])))
    np.savez_compressed(out/f"{k}-reference.npz",states=reference,period=period)
    for amplitude in (0.,1e-4):
        for seed in ((0,) if amplitude==0 else (1041,1042,1043)):
            rng=np.random.default_rng(seed);direction=rng.normal(size=6);direction[1]=0
            start=initial+amplitude*direction/np.linalg.norm(direction)
            label=f"{k}-{amplitude}-{seed}"
            init=out/f"{label}-initial.txt"
            np.savetxt(init,start,fmt="%.17g")
            for steps in (128,256,512):
                result=subprocess.check_output([str(exe),str(init),str(k),str(period),str(steps)],text=True)
                samples=np.array([[float(v) for v in line.split(",")] for line in result.splitlines()])
                distance=np.linalg.norm(samples[:,None,1:]-reference[None,:,:],axis=2).min(axis=1)
                assert len(distance)>100 and np.isfinite(distance).all()
                np.savez_compressed(out/f"{label}-{steps}.npz",crossings=samples,distance=distance)
                final=np.median(distance[-20:])
                rows.append(dict(K=k,amplitude=amplitude,seed=seed,steps=steps,
                                 crossings=len(samples),first=distance[0],final=final,
                                 ratio=final/amplitude if amplitude else "",returns=bool(final<1e-5)))
assert len(rows)==48
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps({str(source):digest(source)},indent=2)+"\n")
