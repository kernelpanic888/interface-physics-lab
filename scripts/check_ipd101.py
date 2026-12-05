"""Shoot the nominal period-two orbit and evaluate transverse Floquet multipliers."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import expm
from src.inspect_data import digest
from src.topology import decode_topology,unique

out=Path("results/IPD-101-period-two")
out.mkdir(exist_ok=False)
source=Path("results/IPD-71-circuit")
inputs={}
threshold=.7+(.7+9)*10000/68000
b=200*(5000000.*10000/(58000.*100000)-1)
def rhs(t,v):
    x,y,z=v
    return np.array([-500*(x+10*y+20*z),10000*x+b*y,10000*(15*max(0,x-threshold)-z)])/10000
def crossing(t,v):return v[0]-threshold
def ycross(t,v):return v[1]
ycross.direction=1
def integrate(v,T,rtol=1e-10,events=None):
    return solve_ivp(rhs,(0,T),v,rtol=rtol,atol=rtol*.01,max_step=.04,events=events,dense_output=True)
seeds=[]
for path in sorted(source.glob("s*.npz")):
    inputs[str(path)]=digest(path)
    with np.load(path) as f:v=f["voltage"]
    idx=np.flatnonzero((v[:-1,1]<0)&(v[1:,1]>=0))
    frac=-v[idx,1]/(v[idx+1,1]-v[idx,1])
    states=v[idx]+frac[:,None]*(v[idx+1]-v[idx])
    times=(idx+frac)/3 # units of 1e-4 s
    for i in range(len(idx)-2):
        T=times[i+2]-times[i]
        if 12<=T<=24:
            seeds.append((np.linalg.norm(states[i+2]-states[i]),str(path),int(idx[i]),states[i,[0,2]],T))
seeds.sort(key=lambda x:x[0])
attempts=[];solutions=[]
for gap,path,index,xz,T in seeds[:12]:
    def residual(q):
        if not 9<q[2]<30:return np.array([1.,1.,(q[2]-18)*.1])
        v=np.array([q[0],0.,q[1]])
        sol=integrate(v,q[2])
        return sol.y[:,-1]-v
    initial=np.r_[xz,T]
    fit=root(residual,initial,tol=1e-10)
    v=np.array([fit.x[0],0.,fit.x[1]])
    period=fit.x[2]
    norm=np.linalg.norm(residual(fit.x))
    accepted=False
    if norm<1e-7 and 12<=period<=24:
        sol=integrate(v,period,events=ycross)
        events=sol.t_events[0]
        internal=events[(events>1e-4)&(events<period-1e-4)]
        accepted=(np.ptp(sol.y[1])>.1 and v[0]>0 and len(internal)==1
                  and np.linalg.norm(sol.sol(internal[0])-v)>1e-3)
    attempts.append(dict(seed_file=path,seed_index=index,initial_gap=gap,initial_x=xz[0],initial_z=xz[1],
                         initial_period=T,fit_x=v[0],fit_z=v[2],period=period,closure=norm,
                         success=bool(fit.success),accepted=bool(accepted),message=str(fit.message)))
    if accepted:solutions.append((v,period,norm))
def write(name,rows):
    with (out/name).open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
write("shooting.csv",attempts)
if not solutions:
    raise SystemExit("No accepted periodic orbit; all attempts retained")
v,T,_=min(solutions,key=lambda x:x[2])
rows=[];orbits=[]
for rtol in (1e-9,1e-11):
    sol=integrate(v,T,rtol,events=crossing)
    bounds=np.r_[0,sol.t_events[0],T]
    active=sol.sol((bounds[:-1]+bounds[1:])/2)[0]>threshold
    closure=np.linalg.norm(sol.y[:,-1]-v)
    for s in np.arange(121)/10:
        monodromy=np.eye(3)
        for left,right,branch in zip(bounds[:-1],bounds[1:],active):
            J=np.array([[-500,-5000,-10000],[10000,b-2000*s,0],[150000 if branch else 0,0,-10000]])/10000
            monodromy=expm(J*(right-left))@monodromy
        values=np.linalg.eigvals(monodromy)
        if s==0:assert np.min(abs(values-1))<1e-4
        rows.append(dict(tolerance=rtol,s=s,largest_abs=max(abs(values)),
                         negative_unstable=sum((abs(values.imag)<1e-8)&(values.real<-1)),
                         multipliers=json.dumps([[z.real,z.imag] for z in values])))
    orbits.append(dict(tolerance=rtol,initial=v.tolist(),period_seconds=T/10000,closure=closure,
                       boundaries=(bounds/10000).tolist(),active=active.tolist()))
write("multipliers.csv",rows)
(out/"orbit.json").write_text(json.dumps(orbits,indent=2)+"\n")
modes=[]
for n in range(1,21):
    graph=unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat")
    inputs[str(graph)]=digest(graph)
    truth,_=decode_topology(np.loadtxt(graph))
    eigen=np.linalg.eigvalsh(np.diag(truth.sum(1))-truth)
    for k in (.05,.10,.20,.95):
        for tol in (1e-9,1e-11):
            selected=[r for r in rows if r["tolerance"]==tol]
            for j in range(1,28):
                s=k*eigen[j]
                values=np.interp(s,[r["s"] for r in selected],[r["largest_abs"] for r in selected])
                modes.append(dict(network=f"R{n}",K=k,tolerance=tol,mode=j,s=s,largest_abs=values))
write("graph-modes.csv",modes)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
