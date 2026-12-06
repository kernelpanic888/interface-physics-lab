"""Independent decoding of released 51-ion Z-basis outcomes."""
from pathlib import Path
from collections import Counter
import io,json,zipfile,hashlib
import numpy as np
import scipy.io
ROOT=Path(__file__).parent/'sources/zenodo17750419'
FILES={'NeelDataZ51.zip':'cb8fab2b025c6675bcdb63afb1876eb6d56394f183b110e85a35f8d06d2f1d3e',
       'DataHLBicL51Ions.zip':'dbc5b744b27719bd87e65ac11cdfc12c2cda5af13301377f322c5c8d9bbf9eb5',
       'state1_2.zip':'8060f1abb5566f5bd7a560610a7481421baa91d9ff0c4ff649778996c1c8b66e'}
def schema():
    out={}
    for fn,sha in FILES.items():
        p=ROOT/fn;assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
        with zipfile.ZipFile(p) as z:
            members=z.namelist(); assert all(n.endswith('.mat') for n in members)
            keys=Counter();cells=Counter();shapes=Counter()
            settings={}
            for n in members:
                b=z.read(n); meta=scipy.io.whosmat(io.BytesIO(b))
                keys.update(k for k,_,_ in meta)
                a=scipy.io.loadmat(io.BytesIO(b))['dataT'].ravel()
                cells[len(a)]+=1;shapes.update(str(x.shape) for x in a)
                if fn.startswith('DataHL'):
                    idx=Counter(int(v) for x in a for v in x[:,0])
                    assert all(1<=k<=200 for k in idx)
                    settings[n]={'unique':len(idx),'multiplicities':dict(Counter(idx.values()))}
        out[fn]={'members':len(members),'keys':dict(keys),'cell_counts':dict(cells),'cell_shapes':dict(shapes),'settings_index_metadata':settings}
    return out
def synthetic():
    X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);I=np.eye(2)
    J=np.kron(Z,I)+np.kron(I,Z)
    XX=np.kron(X,X);YY=np.kron(Y,Y)
    comm=lambda A,B:A@B-B@A
    assert np.max(abs(comm((XX+YY)/2,J)))==0
    assert np.allclose(comm((2*XX+YY)/2,J),-1j*(np.kron(Y,X)+np.kron(X,Y)))
    proj=[np.diag(np.diag(J)==a).astype(complex) for a in [-2,0,2]]
    jump=np.kron(Z,I)
    flip=np.kron(np.array([[0,1],[0,0]],complex),I)
    adj=lambda L,P:L.conj().T@P@L-(L.conj().T@L@P+P@L.conj().T@L)/2
    assert all(np.max(abs(comm((XX+YY)/2,P)))==0 and np.max(abs(adj(jump,P)))==0 for P in proj)
    assert any(np.max(abs(adj(flip,P)))>0 for P in proj)
    # m=0 deterministically vs equal mixture of m=-2,+2: same mean, different sector.
    assert 0==(-2+2)/2
    return {'equal_XY_and_Z_dephasing_projectors_preserved':True,'unequal_XY_commutator_nonzero':True,
            'spin_flip_breaks':True,'same_mean_distinct_sector_witness':{'initial':[0,1,0],'final':[.5,0,.5]}}
def run():
    skl=schema();syn=synthetic()
    with zipfile.ZipFile(ROOT/'NeelDataZ51.zip') as z:
        g=scipy.io.loadmat(io.BytesIO(z.read(z.namelist()[0])))['dataT'].ravel()
    assert len(g)==20 and all(a.shape==(11,51) for a in g)
    g=np.stack(g);t=g[0,:,0]
    assert np.all(g[:,:,0]==t) and np.array_equal(t,np.arange(11)*1000)
    vals=g[:,:,1:]
    assert np.isfinite(vals).all() and (vals>=0).all() and (vals<2**51).all() and (vals==np.floor(vals)).all()
    a=vals.astype(np.uint64)
    # Independent decoders: Python int bit_count and explicit bit shifts.
    count=np.array([int(v).bit_count() for v in a.ravel()],dtype=int).reshape(a.shape)
    bits=np.zeros_like(count)
    for j in range(51):bits+=((a>>j)&1).astype(int)
    assert np.array_equal(bits,count)
    m=51-2*count; ideal=-1
    sectors=np.arange(-51,52,2)
    distr=np.array([[np.count_nonzero(m[:,j,:]==k) for k in sectors] for j in range(11)])/1000
    dif=m.mean(axis=(0,2))-m[:,0,:].mean()
    cellm=m.mean(axis=2);cellp=(m==ideal).mean(axis=2)
    rng=np.random.default_rng(20261206);B=5000
    idx=rng.integers(20,size=(B,20))
    # Pair by archived cell index; unpaired resampling sensitivity.
    mean_diff=(cellm[idx].mean(axis=1)-cellm[idx,0].mean(axis=1)[:,None])
    sec_diff=(cellp[idx].mean(axis=1)-cellp[idx,0].mean(axis=1)[:,None])
    idx2=rng.integers(20,size=(B,20))
    un_mean=(cellm[idx].mean(axis=1)-cellm[idx2,0].mean(axis=1)[:,None])
    un_sec=(cellp[idx].mean(axis=1)-cellp[idx2,0].mean(axis=1)[:,None])
    q=lambda arr,j:np.quantile(arr[:,j],[.025,.975]).tolist()
    out=[]
    for j,v in enumerate(t):
        out.append(dict(time_us=int(v),shots=1000,mean=float(m[:,j,:].mean()),sd=float(m[:,j,:].std(ddof=1)),
          change=float(dif[j]),ideal_sector=float(cellp[:,j].mean()),sector_change=float(cellp[:,j].mean()-cellp[:,0].mean()),
          TV_to_t0=float(np.abs(distr[j]-distr[0]).sum()/2),TV_to_ideal=float(1-cellp[:,j].mean()),
          cell_mean_range=[float(cellm[:,j].min()),float(cellm[:,j].max())],
          cell_sector_range=[float(cellp[:,j].min()),float(cellp[:,j].max())],
          paired_mean_change_ci=q(mean_diff,j),paired_sector_change_ci=q(sec_diff,j),
          unpaired_mean_change_ci=q(un_mean,j),unpaired_sector_change_ci=q(un_sec,j),
          distribution={str(k):int(round(1000*p)) for k,p in zip(sectors,distr[j]) if p}))
    return {'schema':1,'archive_structure':skl,'synthetic':syn,'shots':int(m.size),'bootstrap_draws':B,
       'max_mean_change':max(abs(r['change']) for r in out),'max_sector_change':max(abs(r['sector_change']) for r in out),
       'mean_tolerance_pass':bool(max(abs(r['change']) for r in out)<=1),
       'sector_tolerance_pass':bool(max(abs(r['sector_change']) for r in out)<=.05),'rows':out}
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
