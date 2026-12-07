"""Fit relative equatorial axis tilt to short words and predict disjoint long words."""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import sys
import numpy as np
from scipy.spatial.transform import Rotation
from ion_readout_transfer import read

root = Path(__file__).parent
grid = np.array(sorted(np.arange(-100,101)*.05, key=abs))


def rotations(angle, tilts):
    axes = np.stack((-np.sin(np.radians(tilts)), np.cos(np.radians(tilts)),
                     np.zeros_like(tilts)), axis=1)
    return dict(x=Rotation.from_rotvec([np.radians(angle),0,0]).as_matrix(),
                y=Rotation.from_rotvec(axes*np.radians(angle)).as_matrix())


def predictions(words, angle, tilts, p0, p1):
    matrices = rotations(angle, tilts)
    states = {'': np.broadcast_to([0.,0.,1.], (len(tilts),3))}
    def state(word):
        if word not in states:
            states[word] = (matrices[word[-1]] @ state(word[:-1])[...,None])[...,0]
        return states[word]
    return np.array([(p0+p1+(p0-p1)*state(w)[:,2])/2 for w in words])


if __name__ == "__main__":
    prior = json.loads((root/'mixed_phase_forecast.json').read_text())
    refs = json.loads((root/'ion_readout_transfer.json').read_text())['rows']
    with gzip.open(root/'mixed_phase_predictions.csv.gz','rt') as stream:
        receipt = list(csv.DictReader(stream))
    files = {}
    for ref in refs:
        name = ref['file']
        path = Path(sys.argv[1])/name
        assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
        prev = prior['runs'][name]
        if 'missing' in prev:
            files[name] = dict(missing=prev['missing'])
            continue
        counts = read(path,515)
        def prob(w):
            k,t = counts[w]
            return k/t
        p0,p1 = prob(''), (prob('xx')+prob('yy'))/2
        train = sorted(w for w in counts if len(w)<=8 and set(w)=={'x','y'})
        test = [r for r in receipt if r['file']==name]
        words = [r['word'] for r in test]
        obs = np.array([prob(w) for w in words])
        alt = np.array(['xx' not in w and 'yy' not in w for w in words])
        result = dict(training=len(train), test=len(test), models={})
        for model,angle in [('nominal',90.), ('common',90.+np.mean(prev['offset_deg']))]:
            fitted = predictions(train,angle,grid,p0,p1)
            loss = np.sum([(pred-prob(w))**2*counts[w][1] for pred,w in zip(fitted,train)],axis=0)
            tilt = grid[np.argmin(loss)]
            forecasts = predictions(words,angle,np.array([0.,tilt]),p0,p1)
            np.testing.assert_allclose(forecasts[:,0],[float(r[model]) for r in test],atol=1e-12,rtol=0)
            err = abs(forecasts-obs[:,None])
            result['models'][model] = dict(tilt_deg=tilt, mae=err.mean(axis=0).tolist(),
                                           alternating_mae=err[alt].mean(axis=0).tolist())
        files[name]=result
    means = {m:{k:np.mean([f['models'][m][k] for f in files.values() if 'models' in f],axis=0).tolist()
                for k in ('mae','alternating_mae')} for m in ('common','nominal')}
    print(json.dumps(dict(files=files,equal_file_means=means),indent=2))
