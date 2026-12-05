"""Refine path orbit and decompose leaf transverse modes."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import expm
from src.inspect_data import digest
out=Path("results/IPD-110-refined-path")
out.mkdir(exist_ok=False)
source=Path("results/IPD-109-asymmetric-path/orbits.json")
previous=json.loads(source.read_text())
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
seeds=[]
for k in (.18,.20):
    rec=next(x for x in previous if x["K"]==k and x["degree"]==2)
    initial=np.array(rec["initial"])
    seeds.append((k,np.r_[initial[0],initial[2:],rec["period_seconds"]*10000]))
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
             autonomous_error="",crossings="",quotient_max="",leaf_max="",message=str(fit.message))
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
                quotient=np.eye(6)
                leaf=np.eye(3)
                for dt,a0,a1 in zip(np.diff(bounds),middle[0]>threshold,middle[3]>threshold):
                    jac=np.zeros((9,9))
                    for i,active in enumerate((a0,a1,a1)):
                        j=3*i;degree=2 if i==0 else 1
                        jac[j:j+3,j:j+3]=[[-500,-5000,-10000],[10000,b-2000*k*degree,0],
                                          [150000 if active else 0,0,-10000]]
                    for i in (4,7):jac[1,i]=jac[i,1]=2000*k
                    monodromy=expm(jac*dt/10000)@monodromy
                    reduced=jac[:6,:6].copy()
                    reduced[1,4]*=2
                    quotient=expm(reduced*dt/10000)@quotient
                    leaf=expm(jac[3:6,3:6]*dt/10000)@leaf
                values=np.linalg.eigvals(monodromy)
                unit=np.argmin(abs(values-1))
                q_values=np.linalg.eigvals(quotient)
                leaf_values=np.linalg.eigvals(leaf)
                # Match each full eigenvalue to the closest value in the union.
                union=list(np.r_[q_values,leaf_values])
                for value in values:
                    match=int(np.argmin([abs(value-x) for x in union]))
                    assert abs(value-union.pop(match))<1e-6
                row.update(quotient_max=max(abs(np.delete(q_values,np.argmin(abs(q_values-1))))),
                           leaf_max=max(abs(leaf_values)))
                row.update(autonomous_error=abs(values[unit]-1),max_nontrivial=max(abs(np.delete(values,unit))))
            orbits.append(dict(stage=stage,K=float(k),degree=float(d),initial=v.tolist(),period_seconds=T/10000,
                               multipliers=[[z.real,z.imag] for z in values]))
    rows.append(row)
    print(stage,k,d,row["accepted"],row["max_nontrivial"],flush=True)
    return fit.x if row["accepted"] else None

for k,guess in seeds.copy():
    shoot(k,2.,guess,"reference")
for k in np.arange(201,221)/1000:
    old_k,old=seeds[-2];last_k,last=seeds[-1]
    forecast=last+(last-old)*(k-last_k)/(last_k-old_k)
    v=shoot(k,2.,forecast,"secant")
    if v is None:v=shoot(k,2.,last,"last")
    if v is not None:seeds.append((k,v))
with (out/"branch.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"orbits.json").write_text(json.dumps(orbits,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps({str(source):digest(source)},indent=2)+"\n")
