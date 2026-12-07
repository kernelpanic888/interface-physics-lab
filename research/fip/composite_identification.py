"""Fit equal-angle rotations to X and XY, then forecast an unseen word family."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from ion_readout_transfer import read

root = Path(__file__).parent
grid = np.arange(-40,41)*.05
errors, tilts = (values.ravel() for values in np.meshgrid(grid,grid))
theta = np.radians(90+errors)
axes = np.stack((-np.sin(np.radians(tilts)),np.cos(np.radians(tilts)),np.zeros_like(tilts)),axis=1)
rx = Rotation.from_rotvec(np.column_stack((theta,0*theta,0*theta)))
ry = Rotation.from_rotvec(axes*theta[:,None])
blocks = {'x':rx, 'xy':ry*rx, 'xxyxyy':ry*ry*rx*ry*rx*rx}
# Cayley-Hamilton identity, checked across the entire parameter grid without
# mapping half-angles to unsigned rotation angles.
q = (ry*rx).as_quat()[:,3]
np.testing.assert_allclose((ry*rx*rx).as_quat()[:,3], np.cos(theta/2)*(2*q-1),atol=1e-14)
# Verify a continuum with exactly nominal composite traces.
for angle in (85,90,95):
    c=np.cos(np.radians(angle/2))
    dot=(c*c-.5)/(1-c*c)
    assert abs(dot)<1
    assert abs(c*c-dot*(1-c*c)-.5)<1e-14


def z_power(block,k):
    v=blocks[block].as_rotvec()
    a=np.linalg.norm(v,axis=1)
    nz=np.divide(v[:,2],a,out=np.zeros_like(a),where=a>0)
    return nz**2+(1-nz**2)*np.cos(k*a)


def analyze(counts):
    def p(w):
        a,b=counts[w]
        return a/b
    high,low=p(''), (p('xx')+p('yy'))/2
    def forecast(g,k):
        return (high+low+(high-low)*z_power(g,k))/2
    loss=np.zeros(len(theta))
    training={}
    for g,lo,hi in [('x',4,128),('xy',4,32)]:
        training[g]=[k for k in range(lo,hi+1) if g*k in counts]
        for k in training[g]:
            loss+=counts[g*k][1]*(forecast(g,k)-p(g*k))**2
    targets=[k for k in range(2,86) if 'xxyxyy'*k in counts]
    result=dict(training=training,targets=targets)
    if len(targets)<2:
        return result
    choices={'nominal':(tilts==0)&(errors==0),'orthogonal':tilts==0,'free':np.ones_like(tilts,dtype=bool)}
    result['models']={}
    for label,valid in choices.items():
        i=np.argmin(np.where(valid,loss,np.inf))
        pred=[forecast('xxyxyy',k)[i] for k in targets]
        obs=[p('xxyxyy'*k) for k in targets]
        result['models'][label]=dict(angle_offset=errors[i],tilt=tilts[i],mae=np.mean(np.abs(np.subtract(pred,obs))),pred=pred)
    result['observed']=obs
    return result


if __name__ == "__main__":
    files={}
    for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
        path=Path(sys.argv[1])/ref['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
        files[path.name]=analyze(read(path,515))
    print(json.dumps(files,indent=2))
