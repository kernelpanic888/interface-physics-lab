"""Estimate contact direction from outer arcs, without extrapolating centers."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import cv2
import numpy as np
from scipy.optimize import least_squares


def calibration(previous):
    centers=previous['centers']
    shapes=[]
    for i in range(56,64):
        for _,_,a,b,angle in centers[str(i)]:
            c,s=np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
            rot=np.array([[c,-s],[s,c]])
            shapes.append(rot@np.diag([a*a/4,b*b/4])@rot.T)
    vals,axes=np.linalg.eigh(np.mean(shapes,axis=0))
    transform=axes@np.diag(vals**-.5)@axes.T
    def slope(indices):
        points=np.asarray([centers[str(i)] for i in indices])
        return np.polyfit(indices,(points[:,1,:2]-points[:,0,:2])@transform,1)[0]
    return transform,slope(range(56,64)),slope(range(70,78))


def measure(frame,threshold,cut,transform,v,w):
    crop=frame[90:127,92:149]
    contours,_=cv2.findContours((crop>threshold).astype('uint8'),cv2.RETR_EXTERNAL,cv2.CHAIN_APPROX_NONE)
    large=[c for c in contours if cv2.contourArea(c)>75]
    assert len(large) in (1,2)
    pts=np.concatenate(large).reshape(-1,2)+[92,90]
    x=pts[:,0]
    fitted=[]
    for mask in (x<=x.min()+cut,x>=x.max()-cut):
        arc=pts[mask]@transform
        # Algebraic initial estimate followed by geometric radial least squares.
        center2=np.linalg.lstsq(np.c_[2*arc,np.ones(len(arc))],(arc**2).sum(axis=1),rcond=None)[0][:2]
        fit=least_squares(lambda p:np.linalg.norm(arc-p[:2],axis=1)-p[2],
                          [*center2,np.linalg.norm(arc-center2,axis=1).mean()])
        assert fit.success
        fitted.append(dict(center=fit.x[:2].tolist(),radius=fit.x[2],
                           pixels=len(arc),rms=float(np.mean(fit.fun**2)**.5)))
    c,d=[np.array(f['center']) for f in fitted]
    n=(d-c)/np.linalg.norm(d-c);t=np.array([-n[1],n[0]])
    return dict(angle=float(np.degrees(np.arctan2(n[1],n[0]))),ratio=float(-(w@n)/(v@n)),
                tangent_change=float((w-v)@t),gap=float(np.linalg.norm(d-c)-sum(f['radius'] for f in fitted)),
                fits=fitted,components=len(large))


def run(video):
    previous=json.loads(Path(__file__).with_name('second_carom_result.json').read_text())
    assert hashlib.sha256(video.read_bytes()).hexdigest()==previous['sha256']
    transform,v,w=calibration(previous)
    cap=cv2.VideoCapture(str(video))
    rows=[]
    for i in [66,67,68]:
        cap.set(cv2.CAP_PROP_POS_FRAMES,i);ok,image=cap.read();assert ok
        gray=cv2.cvtColor(image,cv2.COLOR_BGR2GRAY)
        for threshold,cut in itertools.product((90,105,120),(7,9,11)):
            rows.append(dict(frame=i,threshold=threshold,cut=cut,
                             **measure(gray,threshold,cut,transform,v,w)))
    cap.release()
    return dict(sha256=previous['sha256'],transform=transform.tolist(),rows=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('video',type=Path)
    print(json.dumps(run(p.parse_args().video),indent=2,allow_nan=False))
