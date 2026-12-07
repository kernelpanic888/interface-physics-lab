"""Read pinned numeric buffers without executing the archive's pickle."""
import hashlib
import json
import pickletools
import sys
from pathlib import Path

import numpy as np


def run(path):
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == '73204830b39dc7d1b8b5be2350fdf47ed61672bbf8b10a35d202f9b7678ac01a'
    buffers = [arg for op, arg, _ in pickletools.genops(raw)
               if op.name in ('BINBYTES', 'BINBYTES8')]
    assert list(map(len, buffers)) == [800, 8000000, 800, 800, 800]
    bias, real, imag, corrected = [np.frombuffer(buffers[i], dtype='<f8') for i in [0, 2, 3, 4]]
    assert np.all(np.diff(bias) >= 0)
    assert np.all(np.isfinite(corrected))
    x = (bias * 1e6 + 9) / 31
    eligible = (x >= 0) & (x <= 5)
    train = eligible & ((np.floor(x / .5) % 2) == 0)
    test = eligible & ~train
    phase = 4*np.pi*x/5
    design = np.column_stack((np.ones(len(x)), np.cos(phase), np.sin(phase)))
    coef = np.linalg.lstsq(design[train], corrected[train], rcond=None)[0]
    predictions = dict(harmonic=design @ coef, mean=np.full(len(x), corrected[train].mean()),
                       source=(1+np.cos(phase))/2)
    return dict(train=int(train.sum()), test=int(test.sum()), excluded=int((~eligible).sum()),
                mae={k:float(np.mean(abs(v[test]-corrected[test]))) for k,v in predictions.items()},
                coefficients=coef.tolist(),
                rows=[dict(bias=float(b), x=float(f), corrected=float(y), train=bool(t), test=bool(s),
                           **{k:float(v[i]) for k,v in predictions.items()})
                      for i,(b,f,y,t,s) in enumerate(zip(bias,x,corrected,train,test))])


if __name__ == '__main__':
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
