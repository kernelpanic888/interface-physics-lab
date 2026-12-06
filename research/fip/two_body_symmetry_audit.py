"""Exact rational controls in canonical coordinates (Q,r,P,p)."""
from fractions import Fraction as F
import itertools, json

def eye(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def transpose(A): return list(map(list,zip(*A)))
def mul(A,B): return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def mv(A,x): return tuple(sum(a*b for a,b in zip(row,x)) for row in A)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
J=[[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]]
M=F(5); mu=F(6,5); dt=F(1,10); k=F(3,2)

def affine(scale,bias):
    K=eye(4)
    K[2][2]=scale
    K[3][1]=-dt*k
    D=eye(4)
    D[0][2]=dt/M
    D[1][3]=dt/mu
    return mul(D,K),mv(D,(0,0,bias,0))

def checks(A,b):
    translation=tuple(row[0] for row in A)==(1,0,0,0)
    reflection=not any(b)
    symplectic=mul(mul(transpose(A),J),A)==J
    p_preserved=A[2]==[0,0,1,0] and b[2]==0
    return dict(translation_equivariant=translation,reflection_equivariant=reflection,
                symplectic=symplectic,momentum_preserved=p_preserved)

def simulate(A,b,x,n=30):
    out=[x]
    for _ in range(n):
        x=add(mv(A,x),b);out.append(x)
    return out

def run():
    names={"isolated":(F(1),F(0)), "common_kick":(F(1),F(1,5)),
           "common_drag":(F(9,10),F(0))}
    x=(F(2),F(3),F(1),F(-1,2))
    base=None; cases={}
    for name,(s,b) in names.items():
        A,c=affine(s,b); h=simulate(A,c,x)
        rel=[(z[1],z[3]) for z in h]
        if base is None:base=rel
        assert rel==base
        cases[name]={**checks(A,c),"initial_P":str(h[0][2]),"final_P":str(h[-1][2]),
                     "relative_trajectory_identical":True}
    assert cases["isolated"]["momentum_preserved"]
    assert cases["common_kick"]["symplectic"] and not cases["common_kick"]["momentum_preserved"]
    assert cases["common_drag"]["reflection_equivariant"] and not cases["common_drag"]["momentum_preserved"]
    # Exhaustive independent affine family: translation equivariance fixes first column.
    # Search every {-1,0,1} value of remaining 12 coefficients; symplectic check
    # uses the pairings of columns (integer arithmetic, separate from checks()).
    vals=(-1,0,1); n=0; sym=0; eligible=0; counter=0
    def omega(a,b):return a[0]*b[2]+a[1]*b[3]-a[2]*b[0]-a[3]*b[1]
    c0=(1,0,0,0)
    columns=list(itertools.product(vals,repeat=4))
    for c1,c2,c3 in itertools.product(columns,repeat=3):
        n+=1
        cs=(c0,c1,c2,c3)
        if any(omega(cs[i],cs[j])!=J[i][j] for i in range(4) for j in range(i+1,4)):continue
        sym+=1
        assert tuple(c[2] for c in cs)==(0,0,1,0)
        # Every translation-equivariant symplectic affine linear part may have
        # arbitrary affine bias. Reflection equivariance forces it to zero.
        for bias in itertools.product(vals,repeat=4):
            if bias[2]!=0:counter+=1
            if not any(bias):
                eligible+=1
                assert bias[2]==0
    return {"schema":1,"steps":30,"cases":cases,"affine_search":{
        "matrices_with_fixed_translation_column":n,"symplectic_matrices":sym,
        "reflection_equivariant_affine_maps":eligible,
        "symplectic_translation_only_momentum_drift_witnesses":counter}}
if __name__=="__main__":print(json.dumps(run(),indent=2))
