"""Example 15, using the printed response matrix (observed rows, ideal columns)."""
import json
from itertools import product
import numpy as np
from scipy.stats import chi2

response = np.array([[.9842,.0049,.0049,.0000],[.0079,.9871,.0000,.0050],
                     [.0079,.0000,.9871,.0050],[.0001,.0079,.0079,.9901]])
efficiency = np.array([.9998,1.0146,.9195,.9265])
observations = {"ZZ":([3708,77,51,3642],[5.4,5.6,5.9,6.0]),
                "XY":([3729,91,102,3662],[5.2,5.3,5.9,6.1]),
                "YX":([3686,102,109,3651],[5.4,5.9,6.1,6.6])}
parity = np.array([1,-1,-1,1])
tail = .025/12
rows = {}
for axis,(raw,acc) in observations.items():
    n = np.asarray(raw)
    def recover(m):
        q = np.linalg.solve(response,(m-acc)/efficiency)
        assert np.allclose(efficiency*(response@q)+acc,m) and q.sum()>0
        return q/q.sum()
    q = recover(n)
    bounds = np.array([chi2.ppf(tail,2*n)/2,chi2.isf(tail,2*n+2)/2]).T
    values = [float(parity@recover(np.array(c))) for c in product(*bounds)]
    rows[axis] = dict(raw=raw,accidentals=acc,observed_contrast=float(parity@n/n.sum()),
                      probabilities=q.tolist(),contrast=float(parity@q),
                      interval=[min(values),max(values)])
s = sum(r['contrast'] for r in rows.values())
lo,hi = np.sum([r['interval'] for r in rows.values()],axis=0)
print(json.dumps(dict(axes=rows,weight=(1+s)/4,interval=[(1+lo)/4,(1+hi)/4],
                      predicted=(1-.5*s)/4,predicted_interval=[(1-.5*hi)/4,(1-.5*lo)/4]),indent=2))
