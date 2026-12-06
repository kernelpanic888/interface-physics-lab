"""Fit inferred generator direction on one-step data and forecast repetitions."""
import json,zipfile
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import differential_evolution
import commutant_audit as c
ROOT=Path(__file__).parent
def superop(H,theta):
    U=expm(-1j*theta*H/2)
    # Schrödinger map on coefficients r_i=Tr(P_i rho)
    return np.column_stack([c.vec(U@A@U.conj().T).real for A in c.basis])
def rms(a):return float(np.sqrt(np.mean(a[1:]**2)))
def run():
    previous=json.load(open(ROOT/'commutant_audit.json'))['results']
    with zipfile.ZipFile(c.ZIP) as z:
        n=next(n for n in z.namelist() if 'tomographic_data_' in n and 'q3q5' in n)
        ps=json.loads(z.read(n))['process_matrices']
    gr=next(r for r in ps if r['identifier']=='gram_matrix');cols=gr['col_order']
    def get(r):return np.array(r['matrix'],float).reshape(16,16)[np.ix_([r['row_order'].index(k) for k in c.labels],[r['col_order'].index(k) for k in cols])]
    B0=get(gr);S0=np.column_stack([c.prep(k) for k in cols]);M=B0@np.linalg.inv(S0)
    results=[]
    for p in previous:
        gate=p['gate'];rec={int(r['parameters']['repetitions']):get(r) for r in ps if r['identifier']==gate}
        assert set(rec)=={1,3,5}
        A=rec[1]@np.linalg.inv(B0)
        nom=c.basis[c.labels.index('ZX' if gate=='RZX' else 'ZZ')]
        for gauge,Mg in [('nominal_readout',np.eye(16)),('nominal_preparation',M)]:
            Wi=p['subspaces']['small'][gauge]['double_commutant_weights']
            H=c.mat(np.array([0]+[Wi[k] for k in c.labels[1:]]))
            assert abs(np.trace(H@H).real/4-1)<1e-10
            inv=np.linalg.inv(Mg)
            def forecast(H,theta,g,k):
                D=np.diag([1]+[g**k]*15)
                return Mg@D@superop(H,theta*k)@inv@B0
            models=[]
            for model,bounds in [('axis_unitary',[(-np.pi,np.pi)]),('axis_depolarizing',[(-np.pi,np.pi),(0,1)])]:
                def loss(x):return rms(forecast(H,x[0],x[1] if len(x)>1 else 1,1)-rec[1])
                opt=differential_evolution(loss,bounds,seed=93,tol=1e-9,polish=True)
                assert opt.success
                theta=float(opt.x[0]);gain=float(opt.x[1]) if len(opt.x)>1 else 1.
                forecasts=[]
                for k in [1,3,5]:
                    b=forecast(H,theta,gain,k)
                    forecasts.append(dict(n=k,rmse=rms(b-rec[k]),invalid=int(np.sum(abs(b[1:])>1+1e-8))))
                models.append(dict(model=model,theta=theta,gain=gain,forecasts=forecasts))
            baselines=[]
            for k in [1,3,5]:
                baselines.append(dict(n=k,nominal_ideal=rms(forecast(nom,.5,1,k)-rec[k]),
                    unconstrained=rms(np.linalg.matrix_power(A,k)@B0-rec[k]),identity=rms(B0-rec[k]),static=rms(rec[1]-rec[k])))
            results.append(dict(gate=gate,gauge=gauge,models=models,baselines=baselines))
    return dict(schema=1,results=results)
if __name__=='__main__':print(json.dumps(run(),indent=2))
