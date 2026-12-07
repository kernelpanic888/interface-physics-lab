"""One-step-only parameter fits on a fixed axis, with held-repetition scoring."""
import json
import zipfile
import numpy as np
from scipy.optimize import minimize_scalar
import commutant_audit as c
from generator_angle_audit import superop

with zipfile.ZipFile(c.ZIP) as archive:
    member, = [n for n in archive.namelist() if 'tomographic_data_' in n and 'q3q5' in n]
    tables=json.loads(archive.read(member))["process_matrices"]
gram=next(r for r in tables if r["identifier"]=="gram_matrix")
cols=gram["col_order"]
def matrix(r):
    return np.asarray(r["matrix"]).reshape(16,16)[np.ix_(
        [r["row_order"].index(k) for k in c.labels],[r["col_order"].index(k) for k in cols])]
base=matrix(gram)
prep=np.column_stack([c.prep(k) for k in cols])
results=[]
for gate in ("RZX","RZZ_cnot_decomp"):
    axis=c.basis[c.labels.index(gate[1:3])]
    measured={int(r["parameters"]["repetitions"]):matrix(r) for r in tables if r["identifier"]==gate}
    for gauge,M in (("readout",np.eye(16)),("preparation",base@np.linalg.inv(prep))):
        initial=np.linalg.solve(M,base)
        def predict(theta,g,n):
            vals=superop(axis,n*theta)@initial
            vals[1:]*=g**n
            return (M@vals)[1:]
        def fit_gain(theta):
            a=predict(theta,0,1)
            b=predict(theta,1,1)-a
            return float(np.clip(np.sum(b*(measured[1][1:]-a))/np.sum(b*b),0,1))
        def loss(theta):
            return float(np.mean((predict(theta,fit_gain(theta),1)-measured[1][1:])**2))
        opt=minimize_scalar(loss,bounds=(0,1),method="bounded",options={"xatol":1e-12})
        assert opt.success
        theta=min((0.,float(opt.x),1.),key=loss)
        assert loss(theta)<=min(loss(v) for v in np.linspace(0,1,101))+1e-13
        fits=[(.5,fit_gain(.5)),(theta,fit_gain(theta))]
        for n in (3,5):
            fixed,free=[predict(t,g,n).ravel() for t,g in fits]
            order=np.argsort(-abs(free-fixed),kind="stable")
            obs=measured[n][1:].ravel()
            def errors(ix):
                return [float(np.sqrt(np.mean((v[ix]-obs[ix])**2))) for v in (fixed,free)]
            cells=[dict(axis=c.labels[i//16+1],prep=cols[i%16],fixed=fixed[i],free=free[i],observed=float(obs[i]),difference=free[i]-fixed[i]) for i in order]
            results.append(dict(gate=gate,gauge=gauge,n=n,fits=fits,all=errors(order),top=errors(order[:60]),cells=cells))
print(json.dumps(results,indent=2))
