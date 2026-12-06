"""Measure three-spoke orientation and compare matched film frames."""
import argparse
import hashlib
import json
from pathlib import Path

import cv2
import numpy as np


def frames(path):
    cap = cv2.VideoCapture(str(path))
    images = []
    while True:
        ok, frame = cap.read()
        if not ok:
            break
        images.append(cv2.cvtColor(frame, cv2.COLOR_BGR2GRAY))
    cap.release()
    return images


def orientation(image, disk, interval):
    x,y,r = disk
    theta = np.arange(360)*np.pi/180
    radial = r*np.linspace(*interval,12)[:,None]
    sample = cv2.remap(image,(x+radial*np.cos(theta)).astype('float32'),
                       (y+radial*np.sin(theta)).astype('float32'),cv2.INTER_LINEAR)
    profile = sample.mean(axis=0)
    coefficient = np.mean(profile*np.exp(3j*theta))
    return np.angle(coefficient), abs(coefficient)


def run(original, candidate):
    old, new = frames(original),frames(candidate)
    assert len(old)==len(new)==33
    def normalized(image):
        # Exclude labels and ruler; retain the moving objects.
        im = cv2.resize(image,(320,240))[10:234,30:293].astype(float)
        return (im-im.mean()).ravel()/np.linalg.norm(im-im.mean())
    correlations=np.stack([normalized(f) for f in old]) @ np.stack([normalized(f) for f in new]).T
    prev=json.loads(Path(__file__).with_name('puck_contact_result.json').read_text())
    assert prev['sha256']==hashlib.sha256(original.read_bytes()).hexdigest()
    loss=np.sum(np.square(prev['primary']['inbound']))-np.sum(np.square(prev['measured']))
    variants=[]
    for interval in [(.35,.75),(.30,.65),(.45,.80)]:
        periods=[]
        for indices in [list(range(4,13)),list(range(18,25))]:
            disks=[]
            for j,label in enumerate(['blue','red']):
                phases,amp=zip(*(orientation(old[i],prev['centers'][str(i)][label],interval) for i in indices))
                angle=np.unwrap(phases)/3
                slope,offset=np.polyfit(indices,angle,1)
                disks.append(dict(rate=slope,r=prev['primary']['radii'][j],indices=indices,
                                  angle=angle.tolist(),min_amplitude=min(amp),
                                  max_step=float(max(abs(np.diff(angle)))),
                                  angular_fit_rms=float(np.mean((angle-slope*np.array(indices)-offset)**2)**.5)))
            periods.append(disks)
        changes=[a['r']**2*(b['rate']**2-a['rate']**2) for a,b in zip(*periods)]
        variants.append(dict(interval=interval,periods=periods,uniform_fraction=.5*sum(changes)/loss,
                             upper_fraction=sum(max(0,x) for x in changes)/loss))
    return dict(candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),
                frame_count=len(old),matched_correlations=np.diag(correlations).tolist(),
                nearest_frames=np.argmax(correlations,axis=1).tolist(),variants=variants)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('original',type=Path)
    p.add_argument('candidate',type=Path)
    args=p.parse_args()
    print(json.dumps(run(args.original,args.candidate),indent=2))
