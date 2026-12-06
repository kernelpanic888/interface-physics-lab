"""Unconstrained nominal Bloch-affine reconstruction from archived QPT CSVs."""
import hashlib,io,itertools,json,re,zipfile,collections
from pathlib import Path
import numpy as np
ROOT=Path(__file__).parent
ZIP=ROOT/'sources/zenodo17541057/data_for_upload.zip'
SHA='cc0ac28f2802c2aae01dc1315648e18ee4251acdc3c6049f89a6fd9460ea7668'
assert hashlib.sha256(ZIP.read_bytes()).hexdigest()==SHA
PREP=['I','X%f2','Y%f2','X']
X=np.array([[0,0,1],[0,-1,0],[1,0,0],[0,0,-1]],float)
Z=np.column_stack([X,np.ones(4)])
assert np.linalg.matrix_rank(Z)==4
def target(g):
    a=np.pi/(2 if '%f2' in g else 1)
    c,s=np.cos(a),np.sin(a)
    if g.startswith('X'):return np.array([[1,0,0],[0,c,-s],[0,s,c]])
    return np.array([[c,0,s],[0,1,0],[-s,0,c]])
def fit(y):
    co=np.linalg.solve(Z,y); A=co[:3].T; b=co[-1]
    U,_,Vt=np.linalg.svd(y.T@X); R=U@np.diag([1,1,np.linalg.det(U@Vt)])@Vt
    gain=float(np.sum(y*(X@R.T))/np.sum(X**2))
    eig=np.linalg.svd(A,compute_uv=False)
    return A,b,R,gain,dict(A=A.tolist(),b=b.tolist(),rotation=R.tolist(),gain=gain,
       singular_values=eig.tolist(),det=float(np.linalg.det(A)),
       orthogonality_defect=float(np.linalg.norm(A.T@A-np.eye(3))),
       translation=float(np.linalg.norm(b)),
       max_pair_distance_change=max(abs(np.linalg.norm(y[i]-y[j])-np.linalg.norm(X[i]-X[j])) for i,j in itertools.combinations(range(4),2)),
       radii=np.linalg.norm(y,axis=1).tolist(),output=y.tolist(),
       criteria=bool(np.linalg.norm(A.T@A-np.eye(3))<=.10 and np.linalg.norm(b)<=.05 and np.linalg.det(A)>0))
def score(y,test,g):
    A,b,R,k,stats=fit(y)
    def err(z):return float(np.sqrt(np.mean(np.sum((z-test)**2,axis=1))))
    stats['heldout_rmse']={name:err(pred) for name,pred in [
       ('affine',X@A.T+b),('rotation',X@R.T),('scaled_rotation',k*X@R.T),('nominal_gate',X@target(g).T)]}
    return stats
def load(z,path):
    data=np.loadtxt(io.BytesIO(z.read(path)),delimiter=',',ndmin=2)
    assert data.shape[1]==7 and len(data)>0 and np.isfinite(data).all(),(path,data.shape)
    pp=data[:,1:]
    limits=dict(min=float(pp.min()),max=float(pp.max()),outside_count=int(np.count_nonzero((pp < -1e-8)|(pp > 1+1e-8))),values=int(pp.size))
    ce=float(np.max(np.abs(pp[:,0::2]+pp[:,1::2]-1)))
    assert ce<1e-8,(path,ce)
    y=np.column_stack([2*data[:,6]-1,1-2*data[:,4],1-2*data[:,2]])
    return y,ce,limits
def synthetic():
    for g in ['X','Y','X%f2','Y%f2']:
        T=target(g); A,b,R,k,s=fit(X@T.T)
        assert np.allclose(A,T) and np.allclose(b,0) and np.allclose(R,T) and s['criteria']
        A,b,R,k,s=fit(.8*X@T.T);assert np.allclose(A,.8*T) and not s['criteria']
        offset=np.array([.1,0,0]);A,b,R,k,s=fit(X@T.T+offset);assert np.allclose(b,offset) and not s['criteria']
def run():
    synthetic();groups=collections.defaultdict(dict); excluded=[]
    with zipfile.ZipFile(ZIP) as z:
        for path in z.namelist():
            if not path.endswith('.csv'):continue
            if '/raw_data/Fig2_QPT/' in path:subset='Fig2'
            elif '/extra_data/data_QPT/set1/' in path:subset='set1'
            else:continue
            if 'phix_test' in path:excluded.append(path);continue
            m=re.search(r'QST_(I|X%f2|Y%f2|X)_(X%f2|Y%f2|X|Y)_(.*)\.csv$',path)
            assert m,path
            prep,g,variant=m.groups();key=(subset,variant,g)
            assert prep not in groups[key]
            groups[key][prep]=path
        assert len(groups)==20 and len(excluded)==1
        rows=[]
        for (subset,variant,g),paths in sorted(groups.items()):
            assert set(paths)==set(PREP),(subset,variant,g,paths)
            yz=[load(z,paths[k]) for k in PREP]
            ys=[a for a,b,c in yz]; row_counts=[len(a) for a in ys]
            full=np.array([y.mean(axis=0) for y in ys])
            row=dict(subset=subset,variant=variant,gate=g,paths=[paths[k] for k in PREP],rows_per_prep=row_counts,
                     complement_error=max(b for a,b,c in yz),probability_limits=[c for a,b,c in yz],full=fit(full)[-1])
            if min(row_counts)>=2:
                even=np.array([y[::2].mean(axis=0) for y in ys]);odd=np.array([y[1::2].mean(axis=0) for y in ys])
                row['even_train']=score(even,odd,g);row['odd_train']=score(odd,even,g)
                row['geometry_criterion_both']=row['even_train']['criteria'] and row['odd_train']['criteria']
            else:row['geometry_criterion_both']=None
            rows.append(row)
    return dict(schema=1,archive_sha256=SHA,numpy_version=np.__version__,excluded=excluded,synthetic_tests=12,groups=rows)
if __name__=="__main__":print(json.dumps(run(),indent=2,allow_nan=False))
