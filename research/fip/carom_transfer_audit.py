"""Extract bright carom disks and score a frozen normal restitution."""
import argparse
import hashlib
import json
from pathlib import Path
import cv2
import numpy as np


def track(path):
    cap=cv2.VideoCapture(str(path))
    trajectory={}
    for i in range(int(cap.get(cv2.CAP_PROP_FRAME_COUNT))):
        ok,frame=cap.read()
        if not ok:
            break
        gray=cv2.cvtColor(frame,cv2.COLOR_BGR2GRAY)
        contours,_=cv2.findContours((gray>105).astype('uint8'),cv2.RETR_EXTERNAL,cv2.CHAIN_APPROX_NONE)
        disks=[]
        for c in contours:
            if not 100<cv2.contourArea(c)<320:
                continue
            (x,y),(a,b),angle=cv2.fitEllipse(c)
            if 10<a<=b<26 and y>25 and 6<x<314:
                disks.append([x,y,a,b,angle])
        if len(disks)==2:
            trajectory[i]=sorted(disks)
    cap.release()
    return trajectory


def estimate(track, before, after, affine=True):
    inbound=np.array([track[i] for i in before])
    matrices=[]
    for _,_,a,b,angle in inbound.reshape(-1,5):
        phase=np.radians(angle)
        rot=np.array([[np.cos(phase),-np.sin(phase)],[np.sin(phase),np.cos(phase)]])
        matrices.append(rot@np.diag([(a/2)**2,(b/2)**2])@rot.T)
    vals,axes=np.linalg.eigh(np.mean(matrices,axis=0))
    transform=axes@np.diag(vals**-.5)@axes.T if affine else np.eye(2)/np.mean(np.sqrt(vals))
    def fit(indices):
        separation=np.array([np.subtract(track[i][1][:2],track[i][0][:2]) for i in indices])
        return np.polyfit(indices,separation@transform,1)
    v,p=fit(before)
    roots=np.roots([v@v,2*v@p,p@p-4])
    assert np.isreal(roots).all()
    time=float(min(roots)); assert before[-1]<time<after[0]
    normal=(p+time*v)/2
    w,_=fit(after)
    approach=float(-v@normal)
    rebound=float(w@normal)
    return dict(time=time,approach=approach,rebound=rebound,ratio=rebound/approach,
                unit='mean fitted disk radii per frame',normal=normal.tolist())


def audit(path):
    tracks=track(path)
    primary=estimate(tracks,range(176,184),range(190,198))
    variants=[estimate(tracks,range(176+i,184+i),range(190+j,198+j),affine)['ratio']
              for i in (-1,0,1) for j in (-1,0,1) for affine in (False,True)]
    return dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),primary=primary,
                windows=[[176,183],[190,197]],ratios=variants,tracks=tracks,
                errors={str(e):abs(primary['ratio']-e) for e in (.5570808143,1,0)})


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('video',type=Path)
    print(json.dumps(audit(p.parse_args().video),indent=2))
