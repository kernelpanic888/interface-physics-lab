"""Score archived separate scans with frozen calibration coefficients."""
import hashlib
import json
import pickletools
import sys
from pathlib import Path
import numpy as np


def run(directory):
    root = Path(__file__).parent
    source = json.loads((root/'bias_calibration.json').read_text())
    coef = np.array(source['coefficients'])
    mean = np.mean([r['corrected'] for r in source['rows'] if r['train']])
    rows = []
    for delay in [.05,.15,.25,.35,.45,.55,.65,.75]:
        scans = []
        for subset in ['Test','Validation']:
            raw = (directory/f'{subset}_{delay}.pkl').read_bytes()
            ops = list(pickletools.genops(raw))
            buffers = [a for op,a,_ in ops if op.name in ('BINBYTES','BINBYTES8')]
            assert list(map(len,buffers)) == [400,800000,400,400,400]
            x,y = (np.frombuffer(buffers[i],dtype='<f8') for i in [0,4])
            assert np.all(np.isfinite(x)) and np.all(np.isfinite(y))
            assert np.all((x>=0)&(x<=5))
            scans.append((x,y,hashlib.sha256(raw).hexdigest()))
        x,y = (np.concatenate([s[i] for s in scans]) for i in [0,1])
        assert len(np.unique(x))==100
        def harmonic(phase):
            return coef[0]+coef[1]*np.cos(phase)+coef[2]*np.sin(phase)
        phase=4*np.pi*x/5
        predictions=dict(scaled=harmonic(phase*delay/.35), unscaled=harmonic(phase),
                         source=(1+np.cos(phase*delay/.35))/2, mean=np.full(len(x),mean))
        rows.append(dict(delay=delay,n=len(x),sha256=[s[2] for s in scans],
                         mae={k:float(np.mean(abs(v-y))) for k,v in predictions.items()},
                         points=[dict(x=float(a),observed=float(b),**{k:float(v[i]) for k,v in predictions.items()})
                                 for i,(a,b) in enumerate(zip(x,y))]))
    return rows


if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),indent=2))
