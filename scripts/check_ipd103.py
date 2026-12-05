"""Refine the exchange-symmetric branch transition."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import expm
from src.inspect_data import digest

out=Path("results/IPD-103-refined-branch")
out.mkdir(exist_ok=False)
source=Path("results/IPD-102-exchange-branch/orbits.json")
previous=json.loads(source.read_text())
threshold=.7+(.7+9)*10000/68000
b=200*(5000000.*10000/(58000.*100000)-1)
def rhs(t,v,k):
    x,y,z=v.reshape(2,3).T
    result=np.column_stack((-500*(x+10*y+20*z),10000*x+b*y+2000*k*(y[::-1]-y),
                            10000*(15*np.maximum(0,x-threshold)-z)))
    return result.ravel()/10000
def cross0(t,v):return v[0]-threshold
def cross1(t,v):return v[3]-threshold
def integrate(v,T,k,tol=1e-10,events=None):
    return solve_ivp(lambda t,v:rhs(t,v,k),(0,T),v,rtol=tol,atol=tol*.01,max_step=.04,
                     events=events,dense_output=True)
def swap(v):return np.r_[v[3:],v[:3]]
def unpack(q):return np.r_[q[0],0.,q[1:5]]
seeds=[]
for k0 in (.40,.42):
    record=next(x for x in previous if abs(x["K"]-k0)<1e-12)
    initial=np.array(record["initial"])
    seeds.append((k0,np.r_[initial[0],initial[2:],record["half_period_seconds"]*10000]))
rows=[];details=[];attempts=[]
for k in np.arange(421,461)/1000:
    def residual(q):
        T=q[-1]
        if not 4<T<16:return np.r_[np.ones(5),5+T]
        v=unpack(q)
        return integrate(v,T,k).y[:,-1]-swap(v)
    old_k,old=seeds[-2]
    last_k,last=seeds[-1]
    forecast=last+(last-old)*(k-last_k)/(last_k-old_k)
    trials=[]
    for guess_name,guess in (("secant",forecast),("last",last)):
        fit=root(residual,guess,tol=1e-10)
        v=unpack(fit.x);T=fit.x[-1]
        gap=np.linalg.norm(residual(fit.x))
        accepted=False
        if gap<1e-7 and 6<=T<=12:
            sol=integrate(v,2*T,k,1e-11,[cross0,cross1])
            closure=np.linalg.norm(sol.y[:,-1]-v)
            sample=sol.sol(np.linspace(0,2*T,2048,endpoint=False)).T
            difference=np.sqrt(np.mean((sample[:,:3]-sample[:,3:])**2))
            accepted=closure<1e-6 and difference>.01
        attempts.append(dict(K=float(k),guess=guess_name,success=bool(fit.success),closure=gap,accepted=bool(accepted),
                             period=float(T),parameters=fit.x.tolist(),message=str(fit.message)))
        if accepted:break
    row=dict(K=k,success=bool(fit.success),half_period=T/10000,exchange_closure=gap,
             accepted=False,full_closure="",difference_rms="",autonomous_error="",max_nontrivial="",
             fundamental_phase="",second_phase="",crossings="",active_fraction0="",active_fraction1="",message=str(fit.message))
    if gap<1e-7 and 6<=T<=12:
        sol=integrate(v,2*T,k,1e-11,[cross0,cross1])
        closure=np.linalg.norm(sol.y[:,-1]-v)
        sample=sol.sol(np.linspace(0,2*T,2048,endpoint=False)).T
        difference=np.sqrt(np.mean((sample[:,:3]-sample[:,3:])**2))
        row.update(full_closure=closure,difference_rms=difference)
        if closure<1e-6 and difference>.01:
            bounds=np.sort(np.r_[0,sol.t_events[0],sol.t_events[1],2*T])
            middle=sol.sol((bounds[:-1]+bounds[1:])/2)
            monodromy=np.eye(6)
            for dt,a0,a1 in zip(np.diff(bounds),middle[0]>threshold,middle[3]>threshold):
                jac=np.zeros((6,6))
                for offset,active in ((0,a0),(3,a1)):
                    jac[offset:offset+3,offset:offset+3]=[[-500,-5000,-10000],[10000,b-2000*k,0],[150000 if active else 0,0,-10000]]
                jac[1,4]=jac[4,1]=2000*k
                monodromy=expm(jac*dt/10000)@monodromy
            values=np.linalg.eigvals(monodromy)
            unit=np.argmin(abs(values-1))
            coeff=np.fft.rfft(sample[:,[1,4]],axis=0)
            phase=np.angle(coeff[1:3,1]/coeff[1:3,0])
            row.update(accepted=True,crossings=len(bounds)-2,
                       active_fraction0=np.sum(np.diff(bounds)[middle[0]>threshold])/(2*T),
                       active_fraction1=np.sum(np.diff(bounds)[middle[3]>threshold])/(2*T),
                       autonomous_error=abs(values[unit]-1),
                       max_nontrivial=max(abs(np.delete(values,unit))),
                       fundamental_phase=phase[0],second_phase=phase[1])
            details.append(dict(K=float(k),initial=v.tolist(),half_period_seconds=T/10000,
                                boundaries_seconds=(bounds/10000).tolist(),
                                multipliers=[[z.real,z.imag] for z in values]))
            seeds.append((k,fit.x))
    rows.append(row)
    print(k,row["accepted"],row["max_nontrivial"],flush=True)
with (out/"branch.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"orbits.json").write_text(json.dumps(details,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps({str(source):digest(source)},indent=2)+"\n")
(out/"attempts.json").write_text(json.dumps(attempts,indent=2)+"\n")
