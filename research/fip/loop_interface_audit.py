"""Synthetic operational phase readout: exact finite central extensions."""
import itertools as it
import random,json
PAIRS=list(it.combinations(range(4),2))
J=((0,0,1,0),(0,0,0,1),(-1,0,0,0),(0,-1,0,0))
def matrix(entries,p):
    A=[[0]*4 for _ in range(4)]
    for (i,j),b in zip(PAIRS,entries): A[i][j]=b%p;A[j][i]=-b%p
    return A
def bilinear(A,v,w,p):
    return sum(v[i]*A[i][j]*w[j] for i in range(4) for j in range(4))%p
def plus(v,w,p):return tuple((a+b)%p for a,b in zip(v,w))
def neg(v,p):return tuple(-a%p for a in v)
def mv(A,v,p):return tuple(sum(a*b for a,b in zip(r,v))%p for r in A)
def transpose(A):return list(zip(*A))
def transformed(A,C,p):
    return matrix([bilinear(A,C[i],C[j],p) for i,j in PAIRS],p)
def pfaffian(A,p):return (A[0][1]*A[2][3]-A[0][2]*A[1][3]+A[0][3]*A[1][2])%p
def loop_oracle(A,v,w,p,gauge=False):
    # Operations are pairs (displacement, phase), group product with a
    # section-dependent phase. Measured closed-loop phase is gauge independent.
    zero=(0,)*4
    def s(v):return (v[0]*v[1]+v[2]**3+2*v[3])%p if gauge else 0
    def product(x,y):
        u,a=x; v,b=y; z=plus(u,v,p)
        return z,(a+b+pow(2,-1,p)*bilinear(A,u,v,p)+s(u)+s(v)-s(z))%p
    def inv(x):
        u,a=x;v=neg(u,p)
        return v,(-a-s(u)-s(v)+s(zero))%p
    x=(v,0);y=(w,0)
    z,a=product(product(product(x,y),inv(x)),inv(y))
    assert z==zero
    return a
def run():
    rng=random.Random(811)
    rows=[]
    for p in (3,5,7):
        basis=[tuple(int(i==j) for j in range(4)) for i in range(4)]
        # Distort the control coordinates: no canonical J hardcoded in inference.
        C=[list(v) for v in basis]; C[0][1]=1; C[1][2]=2; C[2][3]=1; C[3][3]=2
        oracle=transformed(J,C,p)
        calibration=[loop_oracle(oracle,basis[i],basis[j],p,True) for i,j in PAIRS]
        inferred=matrix(calibration,p)
        assert inferred==oracle and pfaffian(inferred,p)
        held=0; gauge=0; reversal=0; bil=0
        for _ in range(3000):
            v,w,u=[tuple(rng.randrange(p) for _ in range(4)) for _ in range(3)]
            a=loop_oracle(oracle,v,w,p)
            assert a==bilinear(inferred,v,w,p);held+=1
            assert a==loop_oracle(oracle,v,w,p,True);gauge+=1
            assert (a+loop_oracle(oracle,w,v,p))%p==0;reversal+=1
            assert loop_oracle(oracle,plus(v,u,p),w,p)==(a+loop_oracle(oracle,u,w,p))%p;bil+=1
        # Relative-only readout on original coordinates e_r,e_p, B13=1
        # (zero-based). Compare all antisymmetric forms with that entry.
        rel=0; nondeg=0; inconsistent_hidden=0
        for entries in it.product(range(p),repeat=6):
            if entries[PAIRS.index((1,3))]!=1:continue
            B=matrix(entries,p);rel+=1
            if pfaffian(B,p):nondeg+=1
            if B[0][2]!=1:inconsistent_hidden+=1
        assert rel==p**5 and nondeg==(p-1)*p**4
        # Coordinate transformations: exact full phase equality vs endpoint-only.
        witnesses=[]
        for name,C in [("identity",basis),
                       ("scale_Q_only",[(2,0,0,0),*basis[1:]]),
                       ("canonical_squeeze",[(2,0,0,0),basis[1],(0,0,pow(2,-1,p),0),basis[3]]),
                       ("invert_all",[neg(v,p) for v in basis])]:
            B=transformed(J,C,p)
            # Independent held-out check of prediction on all basis pairs.
            phase_pass=all(loop_oracle(J,C[i],C[j],p)==loop_oracle(J,basis[i],basis[j],p)
                           for i,j in PAIRS)
            assert phase_pass==(B==matrix([J[i][j] for i,j in PAIRS],p))
            witnesses.append({"name":name,"endpoint_translation_preserved":True,"phase_preserved":phase_pass})
        assert [w["phase_preserved"] for w in witnesses]==[True,False,True,True]
        rows.append({"p":p,"calibration_pairs":6,"inferred_form":inferred,
                     "holdout_compositions":held,"gauge_checks":gauge,"reversal_checks":reversal,
                     "additivity_checks":bil,"relative_only_compatible_forms":rel,
                     "relative_only_nondegenerate_forms":nondeg,
                     "relative_only_different_hidden_pairing":inconsistent_hidden,
                     "witnesses":witnesses})
    return {"schema":1,"seed":811,"rows":rows}
if __name__=="__main__":print(json.dumps(run(),indent=2))
