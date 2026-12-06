"""Pre/post-calibrated repeated process forecasting with held-out observables."""
from pathlib import Path
import hashlib,zipfile,json,collections
import numpy as np
ROOT=Path(__file__).parent
ZIP=ROOT/'sources/zenodo18759706/hardware_demonstration_data.zip'
SHA='e865d4209dc36fb9f2053b4d19e418b0005f620bc1d0f918cd6a7275797461e9'
assert hashlib.sha256(ZIP.read_bytes()).hexdigest()==SHA
def rms(A):return float(np.sqrt(np.mean(np.abs(A)**2)))
def getmat(r,rows,cols):
    assert len(set(r['row_order']))==len(rows)==16 and len(set(r['col_order']))==len(cols)==16
    assert set(rows)==set(r['row_order']) and set(cols)==set(r['col_order'])
    A=np.array(r['matrix'],dtype=float).reshape(16,16)
    assert np.isfinite(A).all()
    return A[np.ix_([r['row_order'].index(k) for k in rows],[r['col_order'].index(k) for k in cols])]
def controls():
    rng=np.random.default_rng(11)
    M=np.eye(4)+rng.normal(size=(4,4))*.1;S=np.eye(4)+rng.normal(size=(4,4))*.1
    c,s=np.cos(.5),np.sin(.5);R=np.array([[1,0,0,0],[0,1,0,0],[0,0,c,-s],[0,0,s,c]])
    for Q in [R,np.diag([1,1,.8,.8])@R]:
        B0=M@S;B1=M@Q@S;F=B1@np.linalg.inv(B0)
        for n in [3,5]:assert np.allclose(np.linalg.matrix_power(F,n)@B0,M@np.linalg.matrix_power(Q,n)@S)
        _,sig,V=np.linalg.svd((B1-B0).T)
        assert sig[-1]<1e-12 and sig[-2]<1e-12
        for w in V[-2:]:
            assert np.allclose(w@(M@np.linalg.matrix_power(Q,5)@S-B0),0)
    swapped=R.copy();swapped[[1,2]]=swapped[[2,1]]
    assert not np.allclose(M@swapped@R@S,np.linalg.matrix_power(M@R@np.linalg.inv(M),2)@B0)
def run():
    controls();results=[];schemas=[]
    with zipfile.ZipFile(ZIP) as z:
        for name in sorted(z.namelist()):
            if '/tomographic_data_' not in name:continue
            ps=json.loads(z.read(name))['process_matrices']
            gram=next(r for r in ps if r['identifier']=='gram_matrix')
            rows,cols=gram['row_order'],gram['col_order'];ii=rows.index('II')
            ix=[k for k in range(16) if k!=ii]
            B0=getmat(gram,rows,cols)
            groups=collections.defaultdict(list)
            for p in ps:groups[p['identifier']].append(p)
            schemas.append(dict(dataset=name,groups=len(groups),matrices=len(ps),
              gram_condition=float(np.linalg.cond(B0)),all_raw_outside=int(sum(np.sum(np.abs(getmat(p,rows,cols))>1+1e-8) for p in ps)),
              all_raw_max_abs=float(max(np.max(np.abs(getmat(p,rows,cols))) for p in ps))))
            for g,rec in sorted(groups.items()):
                if len(rec)<2:continue
                field='layers' if 'layers' in rec[0]['parameters'] else 'repetitions'
                lookup={int(r['parameters'][field]):getmat(r,rows,cols) for r in rec}
                assert 1 in lookup and set(lookup) in ({1,5},{1,3,5})
                B1=lookup[1];A=B1@np.linalg.inv(B0)
                eig=np.linalg.eigvals(A)
                _,s,Vt=np.linalg.svd((B1-B0)[ix,:].T,full_matrices=False)
                dirs=[]
                for kind,indices in [('fixed',range(12,15)),('changing',range(3))]:
                    for j in indices:
                        w=Vt[j].copy()
                        if w[np.argmax(abs(w))]<0:w=-w
                        vals=[]
                        for n,B in sorted(lookup.items()):
                            drift=w@(B-B0)[ix,:]
                            vals.append(dict(n=n,rms=rms(drift),max_abs=float(np.max(abs(drift)))))
                        dirs.append(dict(kind=kind,sv_index=j,coefficients=dict(zip([rows[i] for i in ix],w.tolist())),residuals=vals,
                                         criterion=bool(all(v['rms']<=.05 for v in vals))))
                forecasts=[]
                for n,B in sorted(lookup.items()):
                    if n==1:continue
                    pred=np.linalg.matrix_power(A,n)@B0
                    forecasts.append(dict(n=n,rmse=rms((pred-B)[ix]),identity_rmse=rms((B0-B)[ix]),static_rmse=rms((B1-B)[ix]),
                     all_row_rmse=rms(pred-B),invalid_nonidentity_forecasts=int(np.sum(abs(pred[ix])>1+1e-8)),
                     max_pred_abs=float(np.max(abs(pred[ix]))),max_obs_abs=float(np.max(abs(B[ix]))),
                     predicted=pred.tolist(),observed=B.tolist()))
                results.append(dict(dataset=name,gate=g,parameter=field,gram_condition=float(np.linalg.cond(B0)),
                   eigenvalues=[[float(x.real),float(x.imag)] for x in sorted(eig,key=lambda x:(x.real,x.imag))],
                   matrix=A.tolist(),singular_values=s.tolist(),directions=dirs,forecasts=forecasts))
    assert len(results)==8
    return {'schema':1,'archive_sha256':SHA,'numpy_version':np.__version__,'schemas':schemas,'families':results}
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
