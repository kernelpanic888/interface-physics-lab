"""Model sensitivity and exact hardware coverage for the paired rotation probe."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from ion_readout_transfer import read

root=Path(__file__).parent


def words(k):
    return ['x'+g*k+'y' for g in ('xxyy','yyxx')]


def probability(word, error, tilt):
    angle = np.pi/2+error
    ops={'x':Rotation.from_rotvec([angle,0,0]),
         'y':Rotation.from_rotvec(angle*np.array([-np.sin(tilt),np.cos(tilt),0]))}
    state=np.array([0.,0.,1.])
    for gate in word:
        state=ops[gate].apply(state)
    return (1+state[2])/2


def signal(k,e,d):
    a,b=words(k)
    return probability(a,e,d)-probability(b,e,d)


design={}
for k in (1,2,4,8):
    h=1e-6
    deriv=[(signal(k,h,0)-signal(k,-h,0))/(2*h),(signal(k,0,h)-signal(k,0,-h))/(2*h)]
    np.testing.assert_allclose(deriv,[0,(-1)**(k+1)*2*k],atol=2e-7)
    for d in np.radians([-4,-.3,0,.3,4]):
        np.testing.assert_allclose(signal(k,0,d),(-1)**(k+1)*np.cos(d)*np.sin(2*k*d),atol=1e-12)
    cases=[dict(error_deg=e,tilt_deg=d,contrast=signal(k,np.radians(e),np.radians(d)))
           for e in (-1,0,1) for d in (-.3,0,.3)]
    effect=abs(signal(k,0,np.radians(.3)))
    shots={str(v):math.ceil(((math.sqrt(math.log(40))+math.sqrt(math.log(5)))/(v*effect))**2)
           for v in (1,.8)}
    design[k]=dict(derivative_per_radian=deriv,cases=cases,shots_per_branch=shots)
coverage={}
for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
    path=Path(sys.argv[1])/ref['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
    counts=read(path,34)
    coverage[path.name]={k:[counts.get(w) for w in words(k)] for k in design}
print(json.dumps(dict(design=design,coverage=coverage),indent=2))
