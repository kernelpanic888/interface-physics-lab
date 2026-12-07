"""Refit the frozen FIP-97 grid for shared word-level beta draws."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from composite_identification import errors, tilts, z_power
from ion_readout_transfer import read

root = Path(__file__).parent
rng = np.random.default_rng(9801)
draws = 4096


def describe(values):
    return dict(point=values[0], quantiles=np.quantile(values[1:],[.025,.5,.975]).tolist(),
                fraction_below_zero=np.mean(values[1:]<0))


def analyze(counts, prior):
    train = [(g,k) for g, lengths in prior['training'].items() for k in lengths]
    test = [('xxyxyy',k) for k in prior['targets']]
    words = sorted({'','xx','yy'} | {g*k for g,k in train+test})
    p = {}
    for w in words:
        k,t = counts[w]
        p[w] = np.r_[k/t, rng.beta(k+.5,t-k+.5,size=draws)]
    lo = (p['xx']+p['yy'])/2
    offset, gain = (p['']+lo)/2,(p['']-lo)/2
    z = np.stack([z_power(g,k) for g,k in train])
    z_test = np.stack([z_power(g,k) for g,k in test])
    weight = np.array([counts[g*k][1] for g,k in train])
    square = weight @ (z*z)
    y = np.stack([p[g*k] for g,k in train])
    obs = np.stack([p[g*k] for g,k in test])
    orth = np.flatnonzero(tilts==0)
    indices = {'orthogonal':[], 'free':[]}
    for start in range(0, draws+1, 128):
        span = slice(start,start+128)
        # Omit the additive, grid-independent term from weighted squared residuals.
        linear = z.T @ (weight[:,None]*(offset[span]-y[:,span]))
        loss = square[:,None]*gain[span]**2+2*gain[span]*linear
        indices['free'].extend(np.argmin(loss,axis=0))
        indices['orthogonal'].extend(orth[np.argmin(loss[orth],axis=0)])
    scores, fixed, fits = {},{},{}
    for model, idx in indices.items():
        pred = offset+gain*z_test[:,idx]
        np.testing.assert_allclose(pred[:,0], prior['models'][model]['pred'], atol=1e-12,rtol=0)
        scores[model]=np.mean(abs(pred-obs),axis=0)
        fixed[model]=np.mean(abs(pred[:,0,None]-obs),axis=0)
        boundary=(abs(tilts[idx])==2)|(abs(errors[idx])==2)
        fits[model]=dict(boundary_fraction=float(np.mean(boundary[1:])),
                         tilt_deg=np.quantile(tilts[idx][1:],[.025,.5,.975]).tolist())
    gap=scores['free']-scores['orthogonal']
    target_gap=fixed['free']-fixed['orthogonal']
    return dict(refit=describe(gap),target_only=describe(target_gap),fits=fits),gap,target_gap


prior=json.loads((root/'composite_identification.json').read_text())
files, gaps, fixed = {},[],[]
for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
    path=Path(sys.argv[1])/ref['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
    r=prior[path.name]
    if 'models' not in r:
        files[path.name]=dict(missing='insufficient target repeats')
        continue
    info,g,f=analyze(read(path,515),r)
    files[path.name]=info
    gaps.append(g)
    fixed.append(f)
gap=np.mean(gaps,axis=0)
print(json.dumps(dict(files=files,refit=describe(gap),target_only=describe(np.mean(fixed,axis=0)),
                      half_quantiles=[np.quantile(v,[.025,.5,.975]).tolist()
                                      for v in np.split(gap[1:],2)]),indent=2,allow_nan=False))
