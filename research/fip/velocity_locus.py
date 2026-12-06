"""Distance from observed velocity to the frictionless outgoing-velocity circle."""
from pathlib import Path
import itertools
import json
import numpy as np
from contact_frame_audit import calibration

HERE=Path(__file__).parent
COEFFICIENTS=(.5570808,.8533805,1.)


def score(v,w):
    speed=np.linalg.norm(v)
    u,z=v/speed,w/speed
    angle=np.linspace(0,np.pi,8192,endpoint=False)
    normals=np.stack((np.cos(angle),np.sin(angle)),axis=1)
    results=[]
    for e in COEFFICIENTS:
        center=(1-e)*u/2
        radius=(1+e)/2
        distance=abs(np.linalg.norm(z-center)-radius)
        points=u-(1+e)*(normals@u)[:,None]*normals
        assert np.allclose(np.linalg.norm(points-center,axis=1),radius)
        numerical=np.linalg.norm(points-z,axis=1).min()
        assert abs(numerical-distance)<np.pi/8192
        for endpoint in [u,-e*u]:
            assert np.isclose(np.linalg.norm(endpoint-center),radius)
        results.append(dict(e=e,distance=float(distance)))
    return dict(v=u.tolist(),w=z.tolist(),speed_ratio=float(np.linalg.norm(z)),scores=results)


def run():
    data=json.loads((HERE/'second_carom_result.json').read_text())
    transform,v,w=calibration(data)
    variants=[]
    for i,j,affine in itertools.product((-1,0,1),(-1,0,1),(False,True)):
        def slope(indices):
            pts=np.array([data['centers'][str(k)] for k in indices])
            relative=pts[:,1,:2]-pts[:,0,:2]
            return np.polyfit(indices,relative@transform if affine else relative,1)[0]
        variants.append(dict(pre=i,post=j,affine=affine,**score(slope(range(56+i,64+i)),slope(range(70+j,78+j)))))
    return dict(primary=score(v,w),variants=variants)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
