"""Cross-check full matched-basis probabilities against physical pair completions."""
import json
from itertools import combinations, product
import numpy as np

I = np.eye(2)
P = [np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
obs = [np.kron(m,m) for m in P]
identity = np.eye(4)
effects = [[np.kron((I+s*m)/2,(I+t*m)/2) for s,t in product((-1,1),repeat=2)] for m in P]
bell = np.array([1,0,0,1])/np.sqrt(2)
grid = sorted(set(np.linspace(0,1,101)) | {1/3})
max_error = 0.
checks = 0
for u in grid:
    c = [-u,u,-u]
    candidate = (identity+sum(ci*m for ci,m in zip(c,obs)))/4
    prob = float(np.real(bell@candidate@bell))
    assert np.isclose(prob,(1-3*u)/4)
    assert (np.linalg.eigvalsh(candidate)[0]<-1e-10)==(u>1/3)
    for i,j in combinations(range(3),2):
        rho = ((identity+c[i]*obs[i])@(identity+c[j]*obs[j]))/4
        assert np.allclose(rho,rho.conj().T) and np.isclose(np.trace(rho),1)
        assert np.linalg.eigvalsh(rho)[0]>=-1e-12
        for axis in (i,j):
            for effect in effects[axis]:
                error = abs(np.trace((rho-candidate)@effect))
                max_error = max(max_error,float(error))
                checks += 1
assert max_error<1e-12
print(json.dumps(dict(grid=len(grid),completions=3*len(grid),outcome_checks=checks,
                      max_probability_error=max_error),indent=2))
