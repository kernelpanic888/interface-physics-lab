"""Combine the FIP-74 simultaneous parity bound with local Bloch-axis errors."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

root = Path(__file__).parent
receipt = json.loads((root/"parity_envelope.json").read_text())
odds = np.asarray(receipt["odds_upper"])

def nominal_lower(measured, delta):
    return np.cos(np.minimum(np.pi,np.arccos(np.clip(measured,-1,1))+2*delta))

def weight_upper(measured, degrees):
    return (1-.5*np.sum(nominal_lower(measured,np.deg2rad(degrees))))/4

cases = []
for r in receipt["points"]:
    t = r["R"]*odds
    measured = 1-2*np.minimum(1,t/(1+t)/(1-r["e"]))
    assert np.isclose(weight_upper(measured,0),r["weight_upper"])
    cases.append(dict(R=r["R"],measured_lower=measured.tolist(),
                      critical_degrees=brentq(lambda d:weight_upper(measured,d),0,90),
                      upper={d:weight_upper(measured,d) for d in (0,5,10)}))

# Independent matrix check: nominal Z on both arms, actual axes tilted in XZ.
rng = np.random.default_rng(75)
z = np.diag([1,-1])
x = np.array([[0,1],[1,0]])
for _ in range(1000):
    psi = rng.normal(size=4)+1j*rng.normal(size=4)
    psi /= np.linalg.norm(psi)
    angles = rng.uniform(-np.pi/2,np.pi/2,2)
    a,b = [np.cos(v)*z+np.sin(v)*x for v in angles]
    observed = np.vdot(psi,np.kron(a,b)@psi).real
    intended = np.vdot(psi,np.kron(z,z)@psi).real
    assert intended >= nominal_lower(observed,max(abs(angles)))-1e-12
# A half-turn on one arm sends the phase-Bell target to an orthogonal state.
bell = np.array([1,0,0,1j])/np.sqrt(2)
projector = np.outer(bell,bell.conj())
candidate = 1.5*np.eye(4)/4 - .5*projector
rotation = np.kron(x,np.eye(2))
rotated = rotation@candidate@rotation.conj().T
fixed = float(np.trace(projector@rotated).real)
covariant = float(np.trace(rotation@projector@rotation.conj().T@rotated).real)
assert np.allclose(np.linalg.eigvalsh(rotated),np.linalg.eigvalsh(candidate))
assert np.isclose(fixed,3/8) and np.isclose(covariant,-1/8)
print(json.dumps(dict(cases=cases,matrix_checks=1000,
                      frame_example=dict(fixed=fixed,rotated_projector=covariant)),indent=2))
