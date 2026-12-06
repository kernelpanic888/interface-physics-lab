"""Exact polynomial controls for a momentum-drift stability bound."""
from fractions import Fraction as F
from itertools import product
import json

d=4; zero=(0,)*d
def C(a):return {zero:F(a)} if a else {}
def var(i):return {tuple(int(j==i) for j in range(d)):F(1)}
def add(*ps):
    out={}
    for p in ps:
        for ex,c in p.items():out[ex]=out.get(ex,0)+c
    return {ex:c for ex,c in out.items() if c}
def scale(p,s):return {ex:c*s for ex,c in p.items() if c*s}
def mul(p,q):
    terms=[]
    for a,c in p.items():
        for b,e in q.items():terms.append({tuple(i+j for i,j in zip(a,b)):c*e})
    return add(*terms)
def derivative(p,i):
    return {tuple(e-int(j==i) for j,e in enumerate(ex)):c*ex[i] for ex,c in p.items() if ex[i]}
def val(p,x):
    ans=F(0)
    for ex,c in p.items():
        for e,t in zip(ex,x):c*=t**e
        ans+=c
    return ans
def cap(p,R):return sum((abs(c)*R**sum(ex) for ex,c in p.items()),F(0))
def matrix(Fs):return [[derivative(p,j) for j in range(d)] for p in Fs]
J=[[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]]
Q,r,P,p=[var(i) for i in range(d)]
def cubic(x):return mul(mul(x,x),x)
def make_map(a,b,c):
    # Nonlinear Q kick, nonlinear P drag and constant kick; then spring kick/drift.
    pp=add(P,scale(cubic(Q),a),scale(cubic(P),b),C(c))
    rr=add(p,scale(r,F(-3,20)))
    return [add(Q,scale(pp,F(1,50))),add(r,scale(rr,F(1,12))),pp,rr]

def limits(Fs,R):
    A=matrix(Fs)
    E=[[add(*(scale(mul(A[k][i],A[l][j]),J[k][l])
              for k in range(d) for l in range(d) if J[k][l]),C(-J[i][j]))
        for j in range(d)] for i in range(d)]
    t=[add(A[i][0],C(-int(i==0))) for i in range(d)]
    rho=add(Fs[2], {ex:c*(-1)**sum(ex) for ex,c in Fs[2].items()})
    # Norms: vector infinity; covector l1; matrix induced infinity.
    eps=sum(cap(v,R) for v in E[0]); tau=sum(cap(v,R) for v in t)
    L=max(sum(cap(v,R) for v in row) for row in A)
    reflection=cap(rho,R)
    return eps,tau,L,reflection,A,E,t

def run():
    cases={"ideal":(0,0,0),"constant_kick":(0,0,F(1,20)),
           "nonlinear_symplectic":(F(1,30),0,0),
           "nonlinear_drag":(0,F(1,30),0),
           "mixed":(F(1,30),F(1,40),F(1,50))}
    results=[]
    for name,args in cases.items():
        Fs=make_map(*args)
        for R in (F(1,2),F(1),F(2)):
            eps,tau,L,rho,A,E,t=limits(Fs,R)
            B=eps+tau*L
            drift=add(Fs[2],scale(P,-1))
            observed=F(0); max_grad=F(0); max_fd_error=F(0); points=0
            # Held-out state grid (not used to build the polynomial norm caps).
            grid=[R*F(i,3) for i in (-3,-2,-1,0,1,2,3)]
            h=F(1,1000)
            for z in product(grid,repeat=d):
                points+=1
                D=abs(val(drift,z)); observed=max(observed,D)
                assert D<=rho/2+max(abs(t) for t in z)*B
                grad=sum((abs(val(derivative(drift,j),z)) for j in range(d)),F(0))
                local_eps=sum((abs(val(q,z)) for q in E[0]),F(0))
                local_tau=sum((abs(val(q,z)) for q in t),F(0))
                local_L=max(sum(abs(val(q,z)) for q in row) for row in A)
                assert grad<=local_eps+local_tau*local_L
                max_grad=max(max_grad,grad)
                # Central finite difference of the complete output map.
                for j in range(d):
                    u=list(z);v=list(z);u[j]+=h;v[j]-=h
                    for i in range(d):
                        fd=(val(Fs[i],u)-val(Fs[i],v))/(2*h)
                        max_fd_error=max(max_fd_error,abs(fd-val(A[i][j],z)))
            results.append(dict(case=name,R=str(R),points=points,eps=str(eps),tau=str(tau),
                                jacobian_bound=str(L),reflection=str(rho),gradient_bound=str(B),
                                worst_grid_gradient=str(max_grad),drift_bound=str(rho/2+R*B),
                                worst_grid_drift=str(observed),fd_max_error=str(max_fd_error)))
    assert results[0]["drift_bound"]=="0"
    assert results[3]["drift_bound"]==results[3]["worst_grid_drift"]=="1/20"
    return {"schema":1,"cases":results,"fd_step":"1/1000"}
if __name__=="__main__":print(json.dumps(run(),indent=2))
