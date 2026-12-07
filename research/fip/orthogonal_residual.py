"""Use short X trains to calibrate the expected terminal-Y contrast."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from ion_readout_transfer import read

root = Path(__file__).parent
rng = np.random.default_rng(9101)


def analyze(counts):
    samples = {}

    def prob(w):
        if w not in samples:
            k, t = counts[w]
            samples[w] = np.r_[k/t, rng.beta(k+.5, t-k+.5, 10000)]
        return samples[w]

    def h(w):
        return prob(w+'y')-prob(w+'yyy')

    def required(n):
        return ['x'*(n+i) for i in range(4)] + ['x'*n+s for s in ('y','yyy')]

    def features(n):
        a,b,c,d = [prob(w) for w in required(n)[:4]]
        return np.stack((np.ones_like(a), a-c, d-b), axis=-1)

    def report(arr):
        return dict(point=arr[0], interval=np.quantile(arr[1:], [.025,.975]).tolist())

    train = [n for n in range(8) if all(w in counts for w in required(n))]
    result = dict(training=train, targets={})
    if len(train)<4 or not all('y'*i in counts for i in (2,4,6)):
        return result
    matrix = np.stack([features(n) for n in train], axis=1)
    if np.linalg.matrix_rank(matrix[0])<3:
        return result
    response = np.stack([h('x'*n) for n in train], axis=-1)
    coef = (np.linalg.pinv(matrix) @ response[...,None]).squeeze(-1)
    gain = (h('y')-h('yyy'))/2
    result['gain'] = report(gain)
    for n in (128,256,512):
        missing = [w for w in required(n) if w not in counts]
        if missing:
            result['targets'][n] = dict(missing=[(len(w),w.count('y')) for w in missing])
            continue
        observed = h('x'*n)
        predicted = (features(n)*coef).sum(axis=-1)
        result['targets'][n] = dict(observed=report(observed), predicted=report(predicted),
                                    residual=report(observed-predicted),
                                    scaled=report((observed-predicted)/gain))
    return result


out = {}
for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
    path = Path(sys.argv[1])/ref['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
    out[path.name] = analyze(read(path, 520))
print(json.dumps(out, indent=2, allow_nan=False))
