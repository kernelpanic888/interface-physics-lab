"""Descriptive retrospective prediction; no claim of mechanism."""
from pathlib import Path
import json,numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize,differential_evolution,minimize_scalar
from scipy.special import comb
ROOT=Path(__file__).parent
N=51;ks=np.arange(N+1)
D=json.load(open(ROOT/'ion_magnetization_audit.json'))
P=np.array([[r['distribution'].get(str(N-2*k),0)/1000 for k in ks] for r in D['rows']])
assert np.allclose(P.sum(axis=1),1)
p0=P[0];times=np.arange(11);M=N-2*ks
def trans(t,a,b):
    if a+b==0:return np.eye(N+1)
    d=-np.expm1(-(a+b)*t)
    q01=a/(a+b)*d;q10=b/(a+b)*d
    T=[]
    for n in ks:
        x=np.arange(n+1);y=np.arange(N-n+1)
        L=comb(n,x)*(1-q10)**x*q10**(n-x)
        R=comb(N-n,y)*q01**y*(1-q01)**(N-n-y)
        T.append(np.convolve(L,R))
    return np.array(T)
def birthdeath(a,b,independent):
    K=np.zeros((N+1,N+1))
    for i in ks:
        if i<N:K[i,i+1]=a*(N-i if independent else 1)
        if i>0:K[i,i-1]=b*(i if independent else 1)
        K[i,i]=-K[i].sum()
    return K
def pred(name,params,t):
    t=float(t)
    if name=='identity':return p0.copy()
    if name=='symmetric_flip':T=trans(t,params[0],params[0])
    if name=='asymmetric_flip':T=trans(t,*params)
    if name=='symmetric_count_walk':T=expm(t*birthdeath(params[0],params[0],False))
    return p0@T
def loss(name,params):
    return float(sum(np.sum((pred(name,params,t)-P[t])**2) for t in (1,2,3)))
def run():
    for a,b in [(0,0),(.02,.03),(.05,.05),(.001,.02)]:
        for t in [0,1,3,10]:
            T=trans(t,a,b)
            assert np.allclose(T,expm(t*birthdeath(a,b,True)),atol=1e-10)
            assert np.allclose(T.sum(axis=1),1) and T.min()>=0
            if a+b>0:
                expected=N*a/(a+b)+(ks-N*a/(a+b))*np.exp(-(a+b)*t)
                assert np.allclose(T@ks,expected)
    results=[]
    for model,bounds in [('identity',[]),('symmetric_flip',[(0,1)]),('asymmetric_flip',[(0,1),(0,1)]),('symmetric_count_walk',[(0,51)])]:
        if not bounds:params=[];fit=loss(model,params)
        else:
            opt=differential_evolution(lambda p:loss(model,p),bounds,seed=11,tol=1e-8,polish=True)
            assert opt.success;params=opt.x.tolist();fit=opt.fun
        rows=[]
        for t in times:
            q=pred(model,params,t);assert np.allclose(q.sum(),1) and q.min()>-1e-10
            rows.append(dict(t_ms=int(t),TV=float(abs(q-P[t]).sum()/2),
                mean_pred=float(q@M),mean_obs=float(P[t]@M),
                sector_pred=float(q[26]),sector_obs=float(P[t,26]),distribution=q.tolist()))
        results.append(dict(model=model,parameters=params,early_squared_loss=fit,
            late_mean_TV=float(np.mean([r['TV'] for r in rows[4:]])),
            late_mean_abs_error=float(np.mean([abs(r['mean_pred']-r['mean_obs']) for r in rows[4:]])),
            late_sector_abs_error=float(np.mean([abs(r['sector_pred']-r['sector_obs']) for r in rows[4:]])),rows=rows))
    return dict(schema=1,early_times_ms=[1,2,3],late_times_ms=list(range(4,11)),results=results)
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
