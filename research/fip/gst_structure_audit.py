"""Independent LGST linear inversion; actual counts, no symmetry constraint."""
import hashlib,itertools,json,re,zipfile
from pathlib import Path
import numpy as np
ROOT=Path(__file__).parent
ZIP=ROOT/'sources/zenodo5146074/2103.03008.zip'
SHA='e3735bfc0d279f4bb9c477297610e686f098f64dc20c6c80b6c0b86d3414e794'
assert hashlib.sha256(ZIP.read_bytes()).hexdigest()==SHA
FID=[(),('Gx',),('Gy',),('Gx','Gx'),('Gx','Gx','Gx'),('Gy','Gy','Gy')]
GATES=['Gi','Gx','Gy']
def required(fid):
    return {p+g+m for p in fid for m in fid for g in [(),*((g,) for g in GATES)]}
def reconstruct(probs,fid):
    B=np.array([[probs[p+m] for p in fid] for m in fid])
    Bg={g:np.array([[probs[p+(g,)+m] for p in fid] for m in fid]) for g in GATES}
    U,s,Vt=np.linalg.svd(B,full_matrices=False)
    assert s[3]>1e-12
    if len(fid)==4:
        F={g:Bg[g]@np.linalg.inv(B) for g in GATES}
        r=B[:,0];e=np.eye(4)[0]
    else:
        U=U[:,:4];V=Vt[:4,:].T
        F={g:U.T@Bg[g]@V@np.diag(1/s[:4]) for g in GATES}
        r=U.T@B[:,0];e=U[0,:]
    return F,r,e,s
def pred(F,r,e,seq):
    for g in seq:r=F[g]@r
    return float(e@r)
def spec(F):
    out={}
    for g,A in F.items():
        ev=sorted(np.linalg.eigvals(A),key=lambda x:(x.real,x.imag))
        defect=max(abs(abs(x)-1) for x in ev)
        out[g]=dict(eigenvalues=[[float(x.real),float(x.imag)] for x in ev],det=float(np.linalg.det(A)),
                    max_unit_modulus_defect=float(defect),spectral_radius=float(max(map(abs,ev))),criterion=bool(defect<=.02))
    return out
def metric(F):
    basis=[]
    for i in range(4):
        for j in range(i,4):
            H=np.zeros((4,4));H[i,j]=H[j,i]=1/(np.sqrt(2) if i!=j else 1);basis.append(H)
    C=np.column_stack([np.concatenate([(A.T@H@A-H).ravel() for A in F.values()]) for H in basis])
    _,s,Vt=np.linalg.svd(C,full_matrices=False)
    H=sum((v*h for v,h in zip(Vt[-1],basis)),np.zeros((4,4)))
    if np.trace(H)<0:H=-H
    return dict(singular_values=s.tolist(),smallest_vector_eigenvalues=np.linalg.eigvalsh(H).tolist())
def synthetic():
    X=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,-1],[0,0,1,0]],float)
    Y=np.array([[1,0,0,0],[0,0,0,1],[0,0,1,0],[0,-1,0,0]],float)
    G={'Gi':np.eye(4),'Gx':X,'Gy':Y};r=np.array([1,0,0,1.]);e=np.array([.5,0,0,.5])
    allseq=required(FID)|{('Gx','Gy','Gx','Gi','Gy')}
    for contraction in [1,.8]:
        GG={g:np.diag([1,contraction,contraction,contraction])@A for g,A in G.items()}
        p={s:pred(GG,r,e,s) for s in allseq}
        for fid in [FID[:4],FID]:
            F,rr,ee,_=reconstruct(p,fid)
            assert all(abs(pred(F,rr,ee,s)-p[s])<1e-10 for s in allseq)
            for g in GATES:
                assert abs(np.linalg.det(F[g])-np.linalg.det(GG[g]))<1e-10
            assert all(d['criterion']==(contraction==1) for d in spec(F).values())
def run():
    synthetic()
    with zipfile.ZipFile(ZIP) as z:
        p=next(n for n in z.namelist() if n.endswith('no_Iz.txt'))
        raw=z.read(p).decode()
    delays=[int(x) for x in re.findall(r'delay_(\d+) 0 count',raw.splitlines()[0])]
    assert len(delays)==39
    counts={}
    for line in raw.splitlines()[1:]:
        if not line.strip() or line.startswith('#'):continue
        label,*c=line.split()
        seq=tuple(re.findall(r'G[xyi]',label))
        assert re.sub(r'[(){}]','',label)==''.join(seq),label
        a=np.array([int(x) for x in c]).reshape(39,2)
        assert np.all(a>=0) and np.all(a.sum(axis=1)>0)
        if seq in counts:assert np.array_equal(counts[seq],a)
        counts[seq]=a
    train=required(FID[:4]);holdout=set(counts)-train
    assert train<=set(counts) and required(FID)<=set(counts)
    rows=[]
    for i,delay in enumerate(delays):
        probs={s:float(a[i,0]/sum(a[i])) for s,a in counts.items()}
        F,r,e,s=reconstruct(probs,FID[:4])
        G,_,_,s2=reconstruct(probs,FID)
        trmean=np.mean([probs[x] for x in train])
        pairs=[(x,probs[x],pred(F,r,e,x)) for x in sorted(holdout)]
        rmse=lambda x:float(np.sqrt(np.mean(x)))
        bad=sum(not 0<=b<=1 for x,a,b in pairs)
        dev=None
        if not bad:
            dev=0.
            for x,a,b in pairs:
                for obs,q in zip(counts[x][i],(b,1-b)):
                    if obs:
                        if q==0:dev=float('inf');break
                        dev+=2*obs*np.log(obs/(sum(counts[x][i])*q))
            if not np.isfinite(dev):dev=None
        rows.append(dict(delay=delay,condition=float(s[0]/s[3]),gram6_singular_values=s2.tolist(),
             holdout_rmse=rmse([(a-b)**2 for x,a,b in pairs]),constant_rmse=rmse([(a-trmean)**2 for x,a,b in pairs]),
             invalid_predictions=bad,binomial_deviance=dev,
             primary=spec(F),secondary=spec(G),joint_metric_primary=metric(F),
             predictions=[{'sequence':''.join(x),'observed':a,'predicted':b,'counts':counts[x][i].tolist()} for x,a,b in pairs],
             maps_primary={g:A.tolist() for g,A in F.items()},maps_secondary={g:A.tolist() for g,A in G.items()}))
    return dict(schema=1,archive_sha256=SHA,member=p,numpy_version=np.__version__,unique_sequences=len(counts),
                train_sequences=len(train),holdout_sequences=len(holdout),total_counts=int(sum(a.sum() for a in counts.values())),rows=rows)
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
