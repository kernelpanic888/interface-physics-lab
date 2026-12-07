"""Test equitable partition conditions with archived phase labels."""
import csv
import json
from pathlib import Path
import numpy as np
from src.inspect_data import digest

source=Path('results/IPD-173-group-memory')
root=Path('results/IPD-176-equitability')
root.mkdir(exist_ok=False)
inputs={}
rows=[]
def track(path):
    inputs[str(path)]=digest(path)
    return path

def measure(spin,A):
    degree=A.sum(axis=1)
    opposite=(degree-spin*(spin@A))/2
    assert np.all(opposite==np.rint(opposite))
    groups=[spin==s for s in [-1,1]]
    def residual(v):
        centered=np.empty_like(v)
        span=np.zeros(len(v))
        for mask in groups:
            assert mask.any(axis=1).all()
            mean=(v*mask).sum(axis=1)/mask.sum(axis=1)
            centered[mask]=(v-mean[:,None])[mask]
            span=np.maximum(span,np.max(np.where(mask,v,-np.inf),axis=1)-np.min(np.where(mask,v,np.inf),axis=1))
        return centered,span
    c,span=residual(opposite)
    nc,nspan=residual(opposite/degree)
    counts=np.bincount(opposite.astype(int).ravel(),minlength=28)
    return dict(rms=float(np.sqrt(np.mean(c*c))),mean_span=float(span.mean()),
                max_span=float(span.max()),equitable=float(np.mean(span==0)),
                uniform=float(np.mean(np.ptp(opposite,axis=1)==0)),
                cut=float(opposite.sum(axis=1).mean()/A.sum()),
                normalized_rms=float(np.sqrt(np.mean(nc*nc))),
                normalized_equitable=float(np.mean(nspan<1e-12)),
                opposite_degree_histogram=json.dumps(counts.tolist()))

graphs={f'R{i}':np.loadtxt(track(Path('results/IPD-142-full-feedback')/f'R{i}-adjacency.txt')).astype(float) for i in range(1,21)}
for path in sorted(source.glob('*.npz')):
    domain,net,rep,history,window=path.stem.split('-',4)
    archive=np.load(track(path),allow_pickle=False)
    spin=archive['spin'][archive['valid']]
    A=graphs[net]
    degree=A.sum(axis=1)
    assert np.all(degree>0) and np.array_equal(A,A.T)
    for mode in ['observed']+list(range(17601,17609)):
        perm=np.arange(28)
        if mode!='observed':
            rng=np.random.default_rng(mode)
            for d in np.unique(degree):
                ids=np.flatnonzero(degree==d)
                perm[ids]=rng.permutation(ids)
        metrics=measure(spin[:,perm],A) if len(spin) else {}
        rows.append(dict(domain=domain,network=net,repeat=int(rep),history=history,window=int(window),
                         mode=mode,n_valid=len(spin),**metrics))
assert len(rows)==220*9
fields=list(next(r for r in rows if r['n_valid']))
with (root/'metrics.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
(root/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
