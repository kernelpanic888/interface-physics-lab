"""Numerical controls for a proved approximate multiplicative-domain bound."""
import numpy as np,json
from fractions import Fraction as Q
rng=np.random.default_rng(5019)
def norm(A):return float(np.linalg.norm(A,2))
def random_herm(d):
    X=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d));A=(X+X.conj().T)/2
    return A/norm(A)
def run():
    maxima=[];cases=0
    for d in [2,4,8]:
        for _ in range(200):
            weights=np.exp(rng.uniform(-5,0,size=d));weights/=weights.sum()
            rho=np.diag(weights);lam=min(weights)
            U=np.diag(np.exp(1j*rng.uniform(-np.pi,np.pi,size=d)))
            p=float(rng.uniform(0,1))
            Phi=lambda A:(1-p)*U.conj().T@A@U+p*np.trace(rho@A)*np.eye(d)
            A,B=random_herm(d),random_herm(d)
            PA,PB=Phi(A),Phi(B)
            ea,eb=norm(PA-A),norm(PB-B)
            DA=Phi(A@A)-PA@PA;DB=Phi(B@B)-PB@PB
            assert min(np.linalg.eigvalsh(DA))>=-1e-10 and min(np.linalg.eigvalsh(DB))>=-1e-10
            assert abs(np.trace(rho@Phi(A))-np.trace(rho@A))<1e-10
            ba,bb=2*norm(A)*ea/lam,2*norm(B)*eb/lam
            assert norm(DA)<=ba+1e-10 and norm(DB)<=bb+1e-10
            cov=norm(Phi(A@B)-PA@PB)
            assert cov<=np.sqrt(norm(DA)*norm(DB))+1e-10
            err=norm(Phi(A@B)-A@B);bound=np.sqrt(ba*bb)+norm(B)*ea+norm(A)*eb
            assert err<=bound+1e-10
            maxima.append(err/bound);cases+=1
    # Exact rational near-nonfaithful family, fixed h not exactly but arbitrarily close.
    out=[]
    h=[Q(0),Q(1,2),Q(1)]
    for delta in [Q(1,10**n) for n in range(1,8)]:
        K=[[1-delta,delta,0],[Q(1,2),0,Q(1,2)],[0,delta,1-delta]]
        pi=[1/(2*(1+delta)),delta/(1+delta),1/(2*(1+delta))]
        assert [sum(pi[i]*K[i][j] for i in range(3)) for j in range(3)]==pi
        phi=lambda v:[sum(k*v1 for k,v1 in zip(row,v)) for row in K]
        ep=max(abs(a-b) for a,b in zip(phi(h),h));q=[a*a for a in h]
        ep2=max(abs(a-b) for a,b in zip(phi(q),q))
        assert ep==delta/2 and ep2==Q(1,4)
        out.append(dict(delta=str(delta),lambda_min=str(min(pi)),fixed_defect=str(ep),square_defect=str(ep2)))
    return dict(schema=1,controls=cases,max_observed_product_error_to_bound=max(maxima),near_nonfaithful_exact=out)
if __name__=='__main__':print(json.dumps(run(),indent=2))
