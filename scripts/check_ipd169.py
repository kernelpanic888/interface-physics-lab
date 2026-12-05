"""Smooth lookup-law periodic orbit shooting and transverse variational audit."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from src.inspect_data import digest
out=Path('results/IPD-169-smooth-floquet');out.mkdir(exist_ok=False)
inputs={};attempts=[];orbits=[];rows=[]
models=[('rate1','typical',58,1.),('preferred','typical',58,.9),('rc60','typical',60,.9),('lowdiode','low_v',56,1.)]
def track(p):inputs[str(p)]=digest(p);return p
def write(name,items):
 if not items:return
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=items[0]);w.writeheader();w.writerows(items)
def ycross(t,v):return v[1]
ycross.direction=1
for name,diode,rc,rate in models:
 table=np.fromfile(track(Path('results/IPD-138-smooth-diode')/f'{diode}.bin'),dtype=np.float64)
 b=200*(5000000.*10000/(rc*1000.*100000)-1)
 def g(x):
  f=(x+12)*1000
  if not 0<=f<len(table)-1:raise ValueError('outside lookup')
  i=int(f);dg=table[i+1]-table[i];return table[i]+(f-i)*dg,dg*1000
 def rhs(t,v):
  x,y,z=v;return np.array([-.05*(x+10*y+20*z),x+b/10000*y,rate*(g(x)[0]-z)])
 def integrate(v,T,rtol=1e-9,events=None):
  return solve_ivp(rhs,(0,T),v,rtol=rtol,atol=rtol*.01,method='DOP853',max_step=.08,events=events,dense_output=True)
 seeds={1:[],2:[]}
 for rep in range(3):
  p=track(Path('data/raw/ipd152')/f'{diode}-{rc}-{rate}-{rep}.bin');v=np.fromfile(p,dtype=np.float64).reshape(30000,3)
  idx=np.flatnonzero((v[:-1,1]<0)&(v[1:,1]>=0));frac=-v[idx,1]/(v[idx+1,1]-v[idx,1]);t=(idx+frac)/3
  states=v[idx]+frac[:,None]*(v[idx+1]-v[idx])
  for k in (1,2):
   for i in range(len(idx)-k):
    T=t[i+k]-t[i]
    if not 6*k<=T<=12*k:continue
    if k==2 and np.linalg.norm(states[i+1]-states[i])<=.01:continue
    seeds[k].append((np.linalg.norm(states[i+k]-states[i]),str(p),int(idx[i]),states[i,[0,2]],T))
 for k in (1,2):
  sols=[]
  for gap,path,idx,xz,T in sorted(seeds[k],key=lambda x:x[0])[:12]:
   def unpack(q):return np.r_[q[0],0.,q[1]]
   def residual(q):
    if not 3*k<q[2]<18*k:return np.r_[2.,2.,(q[2]-9*k)*.1]
    try:
     v=unpack(q);sol=integrate(v,q[2]);return sol.y[:,-1]-v if sol.success else np.full(3,10.)
    except (ValueError,FloatingPointError):return np.full(3,10.)
   accepted=False;period=None;closure=None;state=None;first_distance=None;message=''
   try:
    fit=root(residual,np.r_[xz,T],tol=1e-10);v=unpack(fit.x);period=float(fit.x[2]);closure=float(np.linalg.norm(residual(fit.x)));state=v.tolist();message=str(fit.message)
    if closure<1e-7 and 6*k<=period<=12*k:
     sol=integrate(v,period,1e-10,ycross);ev=sol.t_events[0];interior=ev[(ev>1e-4)&(ev<period-1e-4)]
     if k==2 and len(interior)==1:first_distance=float(np.linalg.norm(sol.sol(interior[0])-v))
     accepted=sol.success and np.ptp(sol.y[1])>.1 and v[0]>0 and len(interior)==k-1 and (k==1 or first_distance>.01)
     if accepted:sols.append((closure,v,period))
   except (ValueError,FloatingPointError) as e:message=str(e)
   attempts.append(dict(model=name,cycles=k,seed_file=path,seed_index=idx,seed_gap=gap,initial_period=T,accepted=int(accepted),closure=closure,period=period,state=json.dumps(state),first_distance=first_distance,message=message))
  write('shooting.csv',attempts)
  if not sols:print(name,k,'no orbit',flush=True);continue
  _,v,T=min(sols,key=lambda x:x[0])
  orbit=dict(model=name,cycles=k,initial=v.tolist(),period_seconds=T/10000,accepted_attempts=len(sols))
  base=integrate(v,T,1e-11,ycross);orbit['closure']=float(np.linalg.norm(base.y[:,-1]-v));orbits.append(orbit)
  for tol in (1e-9,1e-11):
   for s in (0,.05,.06,.12,.2,.285,.5,1,2):
    def variational(t,q):
     x,y,z=q[:3];_,d=g(x)
     J=np.array([[-.05,-.5,-1.],[1.,(b-2000*s)/10000,0.],[rate*d,0.,-rate]])
     return np.r_[rhs(t,q[:3]),(J@q[3:].reshape(3,3)).ravel()]
    try:
     res=solve_ivp(variational,(0,T),np.r_[v,np.eye(3).ravel()],rtol=tol,atol=tol*.01,method='DOP853',max_step=.08)
     assert res.success
     M=res.y[3:,-1].reshape(3,3);ev=np.linalg.eigvals(M);unit=float(np.min(abs(ev-1))) if s==0 else None
     rows.append(dict(model=name,cycles=k,tolerance=tol,s=s,largest_abs=float(max(abs(ev))),negative_unstable=int(np.sum((abs(ev.imag)<1e-8)&(ev.real<-1))),autonomous_error=unit,closure=float(np.linalg.norm(res.y[:3,-1]-v)),multipliers=json.dumps([[z.real,z.imag] for z in ev]),status='ok'))
    except (ValueError,FloatingPointError,AssertionError) as e:
     rows.append(dict(model=name,cycles=k,tolerance=tol,s=s,largest_abs=None,negative_unstable=None,autonomous_error=None,closure=None,multipliers=None,status=str(e)))
  write('multipliers.csv',rows);(out/'orbits.json').write_text(json.dumps(orbits,indent=2)+'\n')
  print(name,k,'accepted',len(sols),'period',T,'closure',orbit['closure'],flush=True)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
assert len(attempts)==96
