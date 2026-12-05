"""Continue a center/leaf cluster orbit and compute full three-node stability."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import expm
from src.inspect_data import digest
out=Path("results/IPD-109-asymmetric-path")
out.mkdir(exist_ok=False)
source=Path("results/IPD-102-exchange-branch/orbits.json")
seed=next(x for x in json.loads(source.read_text()) if x["K"]==.20)
threshold=.7+(.7+9)*10000/68000
b=200*(5000000.*10000/(58000.*100000.)-1)
def rhs(t,v,k,d):
    x,y,z=v.reshape(2,3).T
    diff=2000*k*np.array([d,1])*(y[::-1]-y)
    return np.column_stack((-500*(x+10*y+20*z),10000*x+b*y+diff,
                            10000*(15*np.maximum(0,x-threshold)-z))).ravel()/10000
def cross0(t,v):return v[0]-threshold
def cross1(t,v):return v[3]-threshold
def y0(t,v):return v[1]
def y1(t,v):return v[4]
y0.direction=y1.direction=1
def integrate(v,T,k,d,tol=1e-10,events=None):
    return solve_ivp(lambda t,v:rhs(t,v,k,d),(0,T),v,rtol=tol,atol=tol*.01,
                     max_step=.05,events=events,dense_output=True)
def unpack(q):return np.r_[q[0],0.,q[1:5]]
initial=np.array(seed["initial"])
start=np.r_[initial[0],initial[2:],seed["half_period_seconds"]*20000]
rows=[];orbits=[]
def shoot(k,d,guess,stage):
    def residual(q):
        T=q[-1]
        if not 9<T<30:return np.r_[np.ones(5),5+T]
        v=unpack(q)
        return integrate(v,T,k,d).y[:,-1]-v
    fit=root(residual,guess,tol=1e-9)
    v=unpack(fit.x);T=fit.x[-1];gap=np.linalg.norm(residual(fit.x))
    row=dict(stage=stage,K=k,degree=d,success=bool(fit.success),accepted=False,period=T/10000,
             closure=gap,difference_rms="",fundamental_phase="",second_phase="",max_nontrivial="",
             autonomous_error="",crossings="",message=str(fit.message))
    if gap<1e-7 and 12<=T<=24:
        sol=integrate(v,T,k,d,1e-11,[cross0,cross1,y0,y1])
        closure=np.linalg.norm(sol.y[:,-1]-v)
        sample=sol.sol(np.linspace(0,T,2048,endpoint=False)).T
        diff=np.sqrt(np.mean((sample[:,:3]-sample[:,3:])**2))
        # Each node must have two upward crossings over one period.
        counts=[np.sum((s[:-1]<0)&(s[1:]>=0)) for s in (sample[:,1],sample[:,4])]
        # A section crossing at the periodic boundary is counted by appending the first sample.
        counts=[np.sum((s<0)&(np.roll(s,-1)>=0)) for s in (sample[:,1],sample[:,4])]
        if closure<1e-6 and diff>.01 and counts==[2,2]:
            coeff=np.fft.rfft(sample[:,[1,4]],axis=0)
            phase=np.angle(coeff[1:3,1]/coeff[1:3,0])
            bounds=np.sort(np.r_[0,sol.t_events[0],sol.t_events[1],T])
            row.update(accepted=True,closure=closure,difference_rms=diff,
                       fundamental_phase=phase[0],second_phase=phase[1],crossings=len(bounds)-2)
            values=[]
            if d==2:
                middle=sol.sol((bounds[:-1]+bounds[1:])/2)
                monodromy=np.eye(9)
                for dt,a0,a1 in zip(np.diff(bounds),middle[0]>threshold,middle[3]>threshold):
                    jac=np.zeros((9,9))
                    for i,active in enumerate((a0,a1,a1)):
                        j=3*i;degree=2 if i==0 else 1
                        jac[j:j+3,j:j+3]=[[-500,-5000,-10000],[10000,b-2000*k*degree,0],
                                          [150000 if active else 0,0,-10000]]
                    for i in (4,7):jac[1,i]=jac[i,1]=2000*k
                    monodromy=expm(jac*dt/10000)@monodromy
                values=np.linalg.eigvals(monodromy)
                unit=np.argmin(abs(values-1))
                row.update(autonomous_error=abs(values[unit]-1),max_nontrivial=max(abs(np.delete(values,unit))))
            orbits.append(dict(stage=stage,K=float(k),degree=float(d),initial=v.tolist(),period_seconds=T/10000,
                               multipliers=[[z.real,z.imag] for z in values]))
    rows.append(row)
    print(stage,k,d,row["accepted"],row["max_nontrivial"],flush=True)
    return fit.x if row["accepted"] else None

current=start
reached=False
for degree in np.arange(20,41)/20:
    v=shoot(.2,degree,current,"degree")
    if v is None:break
    current=v
    if degree==2:reached=True
if reached:
    for label,grid in (("down",np.arange(9,0,-1)/50),("up",np.arange(11,51)/50)):
        current_branch=current
        for k in grid:
            v=shoot(k,2.,current_branch,label)
            if v is not None:current_branch=v
with (out/"branch.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"orbits.json").write_text(json.dumps(orbits,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps({str(source):digest(source)},indent=2)+"\n")
