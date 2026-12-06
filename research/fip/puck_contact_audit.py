"""Predict two-puck velocities using inbound geometry; score separate later frames."""
import argparse
import hashlib
import json
from pathlib import Path

import cv2
import numpy as np


def circles(frame):
    grey = cv2.cvtColor(frame, cv2.COLOR_BGR2GRAY)
    edges = cv2.Canny(grey, 35, 90)
    contours, _ = cv2.findContours(edges, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    disks = {}
    for contour in contours:
        if len(contour) < 40:
            continue
        (x, y), (a, b), _ = cv2.fitEllipse(contour)
        if not (30 < x < 298 and 18 < y < 222 and 28 < min(a,b) <= max(a,b) < 39):
            continue
        patch = frame[int(y)-7:int(y)+8, int(x)-7:int(x)+8].astype(float)
        blue, _, red = patch.mean(axis=(0, 1))
        label = 'blue' if blue > red else 'red'
        assert label not in disks
        disks[label] = [x, y, (a+b)/4]
    return disks


def predict(track, start, end, dr):
    fits = []
    radii = []
    for label in ('blue','red'):
        data = np.array([track[i][label] for i in range(start,end+1)])
        fits.append(np.polyfit(np.arange(start,end+1),data[:,:2],1))
        radii.append(float(np.median(data[:,2])))
    velocities, offsets = np.transpose(fits,(1,0,2))
    dv, dx = velocities[1]-velocities[0], offsets[1]-offsets[0]
    roots = np.roots([dv@dv,2*dx@dv,dx@dx-(sum(radii)+dr)**2])
    assert np.isreal(roots).all() and min(roots)>end
    time = float(min(roots))
    normal = dx+time*dv
    normal /= np.linalg.norm(normal)
    impulse = (dv@normal)*normal
    return dict(inbound=velocities.tolist(),radii=radii, time=time, normal=normal.tolist(),
                forecast=(velocities+np.array([impulse,-impulse])).tolist())


def analyze(path, score):
    capture = cv2.VideoCapture(str(path))
    track = {}
    for i in range(int(capture.get(cv2.CAP_PROP_FRAME_COUNT)) if score else 13):
        ok, frame = capture.read()
        assert ok
        track[i] = circles(frame)
    capture.release()
    primary = predict(track,4,12,0)
    result = dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),primary=primary)
    if score:
        first = int(np.ceil(primary['time']))+2
        window = list(range(first, first+7))
        def evaluate(indices):
            measured = np.array([np.polyfit(indices,[track[i][c][:2] for i in indices],1)[0]
                                 for c in ('blue','red')])
            incoming = np.array(primary['inbound'])
            errors = {label: float(np.sqrt(np.mean((measured-pred)**2))) for label,pred in
                      [('elastic',primary['forecast']),('unchanged',incoming),('full_swap',incoming[::-1])]}
            return measured.tolist(),errors
        measured, errors = evaluate(window)
        sensitivity = []
        for lo,hi in [(3,11),(4,12),(5,12)]:
            for dr in [-1,0,1]:
                candidate = predict(track,lo,hi,dr)
                for shift in [-1,0,1]:
                    obs,_ = evaluate([i+shift for i in window])
                    sensitivity.append(float(np.sqrt(np.mean((np.array(obs)-candidate['forecast'])**2))))
        result.update(window=window, measured=measured, errors=errors,
                      sensitivity=sensitivity, centers=track)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('video', type=Path)
    parser.add_argument('--score',action='store_true')
    args=parser.parse_args()
    print(json.dumps(analyze(args.video,args.score),indent=2,allow_nan=False))
