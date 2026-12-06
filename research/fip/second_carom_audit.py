"""Score a fixed restitution on the second PhysTrack film."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from carom_transfer_audit import track, estimate


def measure(tracks, incoming, outgoing, diameter, affine):
    pairs=np.asarray([tracks[i] for i in incoming])
    shapes=[]
    for _,_,a,b,angle in pairs.reshape(-1,5):
        c,s=np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
        rotation=np.array([[c,-s],[s,c]])
        shapes.append(rotation @ np.diag([a*a/4,b*b/4]) @ rotation.T)
    vals,axes=np.linalg.eigh(np.mean(shapes,axis=0))
    transform=(axes @ np.diag(vals**-.5) @ axes.T if affine else np.eye(2)/np.mean(np.sqrt(vals)))
    def fit(indices):
        points=np.asarray([tracks[i] for i in indices])
        return np.polyfit(indices,(points[:,1,:2]-points[:,0,:2])@transform,1)
    v,p=fit(incoming)
    roots=np.roots([v@v,2*p@v,p@p-diameter**2])
    if not np.isreal(roots).all() or not incoming[-1]<min(roots)<outgoing[0]:
        return dict(valid=False)
    time=float(min(roots))
    n=(time*v+p)/diameter
    t=np.array([-n[1],n[0]])
    w,_=fit(outgoing)
    return dict(valid=True,contact=time,normal=n.tolist(),ratio=float(-(w@n)/(v@n)),
                approaching=float(-v@n),separating=float(w@n),
                tangent_before=float(v@t),tangent_after=float(w@t))


def audit(video):
    tracks=track(video)
    def score(i,j,k,affine):
        return measure(tracks,range(56+i,64+i),range(70+j,78+j),2*k,affine)
    primary=score(0,0,1,True)
    check=estimate(tracks,range(56,64),range(70,78))
    assert np.isclose(check['ratio'],primary['ratio'])
    variants=[dict(pre=i,post=j,scale=k,affine=a,**score(i,j,k,a))
              for i,j,k,a in itertools.product((-1,0,1),(-1,0,1),(.95,1,1.05),(False,True))]
    return dict(sha256=hashlib.sha256(video.read_bytes()).hexdigest(),frames=list(range(55,80)),
                centers={i:tracks.get(i) for i in range(55,80)},primary=primary,variants=variants)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('video',type=Path)
    print(json.dumps(audit(p.parse_args().video),indent=2,allow_nan=False))
