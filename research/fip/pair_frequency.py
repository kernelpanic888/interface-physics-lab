"""Profile the XY rotation angle using calibration-only repeated-pair words."""
import csv
import gzip
import json
import hashlib
import sys
from pathlib import Path
import numpy as np
from ion_readout_transfer import read
from relative_axis_tilt import predictions

root = Path(__file__).parent
grid = np.linspace(114.,126.,6001)
prior = json.loads((root/'mixed_phase_forecast.json').read_text())['runs']
refs = json.loads((root/'ion_readout_transfer.json').read_text())['rows']
with gzip.open(root/'mixed_phase_predictions.csv.gz','rt') as stream:
    receipt = [r for r in csv.DictReader(stream) if len(r['word'])>80]


def score(counts, ks, theta, held):
    k,t = np.array([counts['xy'*n] for n in ks]).T
    waves = np.cos(np.radians(grid[:,None])*ks)
    design = np.stack((np.ones_like(waves),waves),axis=-1)*np.sqrt(t)[None,:,None]
    target = k/np.sqrt(t)
    coef = (np.linalg.pinv(design) @ target)
    loss = np.sum(((design @ coef[:,:,None])[:,:,0]-target)**2,axis=1)
    minima = np.flatnonzero((loss<=np.r_[np.inf,loss[:-1]]) & (loss<=np.r_[loss[1:],np.inf]))
    best = np.argmin(loss)
    gamma = grid[best]
    a = np.radians(theta/2)
    dot = (np.cos(a)**2-np.cos(np.radians(gamma/2)))/np.sin(a)**2
    result = dict(ks=ks,gamma=gamma,dot=dot,minima=[[grid[i],loss[i]] for i in minima])
    if abs(dot)>1:
        return result
    tilt = np.degrees(np.arccos(dot))-90
    words = [r['word'] for r in held]
    def prob(w):
        a,b = counts[w]
        return a/b
    pred=predictions(words, theta,np.array([0.,tilt]),prob(''),(prob('xx')+prob('yy'))/2)
    if all('common' in r for r in held):
        np.testing.assert_allclose(pred[:,0],[float(r['common']) for r in held],rtol=0,atol=1e-12)
    err=abs(pred-np.array([prob(w) for w in words])[:,None])
    alt=np.array(['xx' not in w and 'yy' not in w for w in words])
    result.update(tilt=tilt,groups={g:dict(count=len(e),mae=e.mean(axis=0).tolist())
                                   for g,e in [('all',err),('alternating',err[alt]),('other',err[~alt])]})
    return result


if __name__ == "__main__":
    out={}
    for ref in refs:
        name=ref['file']
        path=Path(sys.argv[1])/name
        assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
        if 'missing' in prior[name]:
            out[name]=dict(missing=prior[name]['missing'])
            continue
        counts=read(path,515)
        out[name]={}
        for label,lower in [('primary',8),('fallback',4)]:
            ks=[k for k in range(lower,41) if 'xy'*k in counts]
            out[name][label]=(score(counts,ks,90+np.mean(prior[name]['offset_deg']),
                                    [r for r in receipt if r['file']==name])
                              if len(ks)>=4 else dict(ks=ks,missing='fewer than four lengths'))
    print(json.dumps(out,indent=2,allow_nan=False))
