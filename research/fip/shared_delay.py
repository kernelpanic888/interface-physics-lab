"""Leave-delay-out model comparison using independently archived training scans."""
import hashlib
import itertools
import json
import pickletools
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares


def predict(p,x,t):
    b,a,decay,k,k0,w,phi=p
    return b+a*np.exp(-decay*t)*np.cos((k*t+k0)*x+w*t+phi)


def fit(x,t,y,free,fixed_time=0.):
    lower=np.array([0,0,0,0,-2,-20,-np.pi])
    upper=np.array([1,1,10,15,2,20,np.pi])
    active=np.array([0,1,2,3,4,5,6] if free else [0,1,2,3,5,6])
    def expand(p):
        result=np.zeros(7)
        result[active]=p
        if not free:
            result[4]=result[3]*fixed_time
        return result
    candidates=[]
    for k,k0,w,phi in itertools.product([4.,7.,10.],[-.5,.5] if free else [0.],[-6.,0.,6.],[-1.,1.]):
        initial=np.array([.5,.45,.5,k,k0,w,phi])
        res=least_squares(lambda p:predict(expand(p),x,t)-y,initial[active],
                          bounds=(lower[active],upper[active]),max_nfev=1500)
        if res.success:
            candidates.append((res.cost,expand(res.x)))
    return min(candidates,key=lambda a:a[0])[1],len(candidates)


def run(directory):
    root=Path(__file__).parent
    prior=json.loads((root/'bias_transfer.json').read_text())
    diagnostic=json.loads((root/'bias_transfer_diagnostic.json').read_text())
    scans=[]
    for row,receipt in zip(prior,diagnostic):
        raw=(directory/f"Train_{row['delay']}.pkl").read_bytes()
        assert hashlib.sha256(raw).hexdigest()==receipt['sha256']
        buffers=[a for op,a,_ in pickletools.genops(raw) if op.name in ('BINBYTES','BINBYTES8')]
        assert list(map(len,buffers))==[800,1600000,800,800,800]
        x,y=[np.frombuffer(buffers[i],dtype='<f8') for i in [0,4]]
        scans.append((x,np.full(len(x),row['delay']),y))
    results=[]
    for i,row in enumerate(prior):
        x,t,y=[np.concatenate([scan[j] for k,scan in enumerate(scans) if k!=i]) for j in range(3)]
        tx,ty=[np.array([p[k] for p in row['points']]) for k in ['x','observed']]
        models={}
        for name,free in [('zero_offset',False),('free_offset',True)]:
            p,n=fit(x,t,y,free)
            v=predict(p,tx,row['delay'])
            models[name]=dict(params=p.tolist(),successful_starts=n,mae=float(np.mean(abs(v-ty))),
                              predictions=v.tolist())
        results.append(dict(delay=row['delay'],frozen=row['mae']['scaled'],mean=row['mae']['mean'],models=models))
    return results


if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),indent=2))
