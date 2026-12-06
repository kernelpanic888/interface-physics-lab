"""Nominal and alternative calibration fixed-space algebra audit."""
from pathlib import Path
import json,zipfile,hashlib,itertools
import numpy as np
ROOT=Path(__file__).parent
ZIP=ROOT/'sources/zenodo18759706/hardware_demonstration_data.zip'
assert hashlib.sha256(ZIP.read_bytes()).hexdigest()=='e865d4209dc36fb9f2053b4d19e418b0005f620bc1d0f918cd6a7275797461e9'
p1={'I':np.eye(2),'X':np.array([[0,1],[1,0]]),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1,-1])}
labels=[''.join(s) for s in itertools.product('IXYZ',repeat=2)]
basis=np.array([np.kron(p1[s[0]],p1[s[1]]) for s in labels],complex)
def mat(w):return np.einsum('i,ijk->jk',w,basis)
def vec(A):return np.einsum('ijk,kj->i',basis,A)/4
assert np.allclose(np.array([vec(A) for A in basis]),np.eye(16))
def qr(Q):
    q,r=np.linalg.qr(Q);assert np.min(abs(np.diag(r)))>1e-10
    return q
def exactspace(g):
    G=basis[labels.index(g)]
    idx=[i for i,A in enumerate(basis) if np.linalg.norm(G@A-A@G)<1e-12]
    assert len(idx)==8
    return np.eye(16)[:,idx]
def stats(Q):
    P=Q@Q.T;As=[mat(w) for w in Q.T]
    jr=[];lr=[]
    for A,B in itertools.product(As,repeat=2):
        for acc,C in [(jr,(A@B+B@A)/2),(lr,(A@B-B@A)/(2j))]:
            v=vec(C);assert np.linalg.norm(v.imag)<1e-10
            acc.append(float(np.linalg.norm(v.real-P@v.real)))
    ranks=sorted([(g,float(np.trace(P@exactspace(g)@exactspace(g).T)/8)) for g in labels[1:]],key=lambda x:-x[1])
    C=np.column_stack([np.concatenate([vec((G@A-A@G)/(2j)).real for A in As]) for G in basis[1:]])
    _,s,Vt=np.linalg.svd(C,full_matrices=False)
    w=Vt[-1]
    if w[np.argmax(abs(w))]<0:w=-w
    return dict(jordan_rms=float(np.sqrt(np.mean(np.square(jr)))),lie_rms=float(np.sqrt(np.mean(np.square(lr)))),
      rank_pauli=ranks,double_commutant_singular=s.tolist(),double_commutant_top=labels[1+int(np.argmax(abs(w)))],
      double_commutant_weights=dict(zip(labels[1:],w.tolist())))
def prep(label):
    # e.g. XpZm: pure X + eigenstate tensor Z - eigenstate
    factors=[]
    for k in (0,2):factors.append((p1['I']+(1 if label[k+1]=='p' else -1)*p1[label[k]])/2)
    return vec(np.kron(*factors)).real*4
def synthetic():
    for g in labels[1:]:
        Q=exactspace(g);s=stats(Q)
        assert s['jordan_rms']<1e-12 and s['lie_rms']<1e-12 and s['rank_pauli'][0][0]==g
        assert s['double_commutant_top']==g and s['double_commutant_singular'][-1]<1e-12
    # Unital stochastic Heisenberg map: transient state 1 -> mixture 0,2.
    K=np.array([[1,0,0],[.5,0,.5],[0,0,1.]])
    h=np.array([0,.5,1])
    assert np.allclose(K@h,h) and not np.allclose(K@(h*h),h*h)
    return True
def run():
    synthetic();rng=np.random.default_rng(493)
    with zipfile.ZipFile(ZIP) as z:
        n=next(n for n in z.namelist() if 'tomographic_data_' in n and 'q3q5' in n)
        ps=json.loads(z.read(n))['process_matrices']
    gram=next(r for r in ps if r['identifier']=='gram_matrix')
    cols=gram['col_order'];S0=np.column_stack([prep(c) for c in cols])
    def get(r):
        a=np.array(r['matrix'],float).reshape(16,16)
        return a[np.ix_([r['row_order'].index(k) for k in labels],[r['col_order'].index(k) for k in cols])]
    B0=get(gram);M=B0@np.linalg.inv(S0)
    assert np.linalg.cond(S0)<30
    result=[]
    random=[]
    for _ in range(128):
        Q=np.zeros((16,8));Q[0,0]=1;Q[1:,1:]=qr(rng.normal(size=(15,7)))
        v=stats(Q);random.append([v['jordan_rms'],v['lie_rms']])
    for gate in ['RZX','RZZ_cnot_decomp']:
        rec={int(r['parameters']['repetitions']):get(r) for r in ps if r['identifier']==gate}
        _,s,Vt=np.linalg.svd((rec[1]-B0)[1:,:].T,full_matrices=False)
        subspaces={}
        for typ,idx in [('small',range(8,15)),('large',range(7))]:
            Q=np.zeros((16,8));Q[0,0]=1;Q[1:,1:]=Vt[list(idx)].T
            subspaces[typ]={}
            for gauge,G in [('nominal_readout',np.eye(16)),('nominal_preparation',M.T)]:
                v=stats(qr(G@Q))
                # Observable drift remains in measured coordinates, independently of interpretation.
                v['subspace_drift_rms']={str(k):float(np.sqrt(np.mean((Q.T@(B-B0))**2))) for k,B in sorted(rec.items())}
                v['random_comparison_fraction_jordan']=sum(a<v['jordan_rms'] for a,b in random)/len(random)
                v['random_comparison_fraction_lie']=sum(b<v['lie_rms'] for a,b in random)/len(random)
                subspaces[typ][gauge]=v
            sens=[]
            for _ in range(64):
                G=np.eye(16);G[1:,1:]+=rng.normal(size=(15,15))*.08
                v=stats(qr(G@Q));sens.append((v['rank_pauli'][0][0],v['jordan_rms'],v['lie_rms']))
            subspaces[typ]['gauge_perturbation']={'top_pauli_counts':{g:sum(r[0]==g for r in sens) for g in labels[1:]},
               'jordan_range':[min(r[1] for r in sens),max(r[1] for r in sens)],'lie_range':[min(r[2] for r in sens),max(r[2] for r in sens)]}
        result.append(dict(gate=gate,sv=s.tolist(),subspaces=subspaces))
    return {'schema':1,'random_controls':128,'random_jordan_median':float(np.median([a for a,b in random])),
            'random_lie_median':float(np.median([b for a,b in random])),'results':result}
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
