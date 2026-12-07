"""Model design for a repeated X rotation with two orthogonal readouts."""
import json
from math import atan2, cos, degrees, radians, sin
import numpy as np

def predict(pairs, error, unequal=False):
    a=radians(90+error)
    rot=np.array([[1,0,0],[0,cos(a),-sin(a)],[0,sin(a),cos(a)]])
    vector=np.linalg.matrix_power(rot,2*pairs)@np.array([0,1,0])
    gain=.98**(2*pairs)
    gains=gain*np.array([1.,.75 if unequal else 1.])
    # Probability differences for the two opposite input preparations.
    offset=np.array([.008,-.006])
    plus=.5+offset+gains*vector[1:]/2
    minus=.5+offset-gains*vector[1:]/2
    assert np.all((np.r_[plus,minus]>=0)&(np.r_[plus,minus]<=1))
    y,z=(-1)**pairs*(plus-minus)
    estimate=degrees(atan2(z,y))/(2*pairs)
    if not unequal:
        assert abs(estimate-error)<1e-10
        assert np.isclose(z,gain*sin(radians(2*pairs*error)))
    return dict(pairs=pairs,input_deg=error,gain=gain,Y_difference=y,Z_difference=z,
                inferred_deg=estimate)

print(json.dumps(dict(equal=[predict(n,e) for n in (1,2,4,8,16) for e in (.997,-.007)],
                      unequal=predict(8,.997,True)),indent=2))
