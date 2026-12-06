"""Descriptive Bell weights from published, corrected four-detector tables."""
import json
from fractions import Fraction

counts = dict(X=[333,39918,38011,440], Y=[38717,401,483,39382], Z=[40230,150,220,39094])
corr = {}
for axis,(pp,pm,mp,mm) in counts.items():
    corr[axis] = Fraction(pp+mm-pm-mp,pp+pm+mp+mm)
signs = dict(phi_plus=[1,-1,1],phi_minus=[-1,1,1],psi_plus=[1,1,-1],psi_minus=[-1,-1,-1])
def weights(scale):
    return {name:(1+scale*sum(s*corr[a] for s,a in zip(sig,"XYZ")))/4 for name,sig in signs.items()}
observed = weights(1)
candidate = weights(Fraction(-1,2))
assert sum(observed.values())==sum(candidate.values())==1
score = 4*observed["phi_minus"]-1
result = dict(corrected_counts=counts,correlations={k:float(v) for k,v in corr.items()},
              bell_weights={k:float(v) for k,v in observed.items()},
              predicted_after_inversion={k:float(v) for k,v in candidate.items()},
              inversion_zero_crossing=float(1/score),
              common_axis_error_to_reach_zero=float((score-2)/3),
              confidence_interval=None)
print(json.dumps(result,indent=2))
