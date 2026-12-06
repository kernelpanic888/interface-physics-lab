"""Numerical cross-check of analytic positivity tests, including endpoints."""
import json
import numpy as np

I = np.eye(2)
P = [I, np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
ops = [np.kron(m,I) for m in P]
def candidate(rho,a):
    weights = [(1-3*a)/4]+[(1+a)/4]*3
    return sum(w*op@rho@op.conj().T for w,op in zip(weights,ops))

bell = np.array([1.,0,0,1.])/np.sqrt(2)
grid = sorted(set(np.linspace(0,1,51))|{1/3})
max_error = 0.
for a in grid:
    for t in grid:
        psi = np.array([np.sqrt(t),0,0,np.sqrt(1-t)])
        rho = candidate(np.outer(psi,psi),a)
        actual = np.linalg.eigvalsh(rho)
        trace = (1-a)/2
        product = t*(1-t)*(1+a)*(1-3*a)/4
        gap = np.sqrt(max(0,trace**2-4*product))
        expected = sorted([(trace-gap)/2,(trace+gap)/2,(1+a)*t/2,(1+a)*(1-t)/2])
        max_error = max(max_error,float(np.max(abs(actual-expected))))
        assert (actual[0]<-1e-10)==(a>1/3 and 0<t<1)
    for v in grid:
        rho = candidate(v*np.outer(bell,bell)+(1-v)*np.eye(4)/4,a)
        expected = (1-3*a*v)/4
        max_error = max(max_error,abs(float((bell@rho@bell).real)-expected))
        assert np.allclose(np.linalg.eigvalsh(rho),[expected]+[(1+a*v)/4]*3)
assert max_error < 1e-8
print(json.dumps(dict(grid_points_per_axis=len(grid),pure_cases=len(grid)**2,
                      noisy_cases=len(grid)**2,max_error=max_error),indent=2))
