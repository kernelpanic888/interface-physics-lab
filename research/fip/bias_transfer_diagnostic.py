"""Fit separate training acquisitions; score the previously inspected test set."""
import hashlib
import json
import pickletools
import sys
import zlib
from pathlib import Path
import numpy as np


def fit(x, y, test, phase_scale, free_phase):
    def design(v):
        phase = phase_scale*v
        cols = [np.ones(len(v)), np.cos(phase)]
        if free_phase:
            cols.append(np.sin(phase))
        return np.column_stack(cols)
    matrix = design(x)
    beta = np.linalg.lstsq(matrix, y, rcond=None)[0]
    return float(np.mean((matrix @ beta-y)**2)), beta, design(test) @ beta


def run(directory):
    prior = json.loads(Path(__file__).with_name('bias_transfer.json').read_text())
    inventory = json.loads((directory/'train_inventory.json').read_text())
    rows = []
    for row in prior:
        delay = row['delay']
        raw = (directory/f'Train_{delay}.pkl').read_bytes()
        provenance, = [r for r in inventory if r['name'].endswith(f'/{delay}.pkl')]
        assert len(raw) == provenance['size'] and zlib.crc32(raw) == provenance['crc']
        assert hashlib.sha256(raw).hexdigest() not in row['sha256']
        buffers = [a for op,a,_ in pickletools.genops(raw) if op.name in ('BINBYTES','BINBYTES8')]
        assert list(map(len,buffers)) == [800,1600000,800,800,800]
        x,y = [np.frombuffer(buffers[i],dtype='<f8') for i in [0,4]]
        tx,ty = [np.array([p[k] for p in row['points']]) for k in ['x','observed']]
        assert np.all(np.isfinite(x)) and np.all(np.isfinite(y)) and np.all((x>=0)&(x<=5))
        phase = 4*np.pi/5*delay/.35
        gain = fit(x,y,tx,phase,False)
        quadrature = fit(x,y,tx,phase,True)
        options = [(s, fit(x,y,tx,phase*s,True)) for s in np.linspace(.5,1.5,201)]
        scale, best = min(options,key=lambda item:item[1][0])
        models = {'gain':gain,'phase':quadrature,'frequency':best}
        rows.append(dict(delay=delay,train_n=len(x),test_n=len(tx),
                         coordinate_overlap=len(set(x)&set(tx)),sha256=hashlib.sha256(raw).hexdigest(),
                         scale=float(scale),frozen_mae=row['mae']['scaled'],
                         mean_mae=row['mae']['mean'],
                         models={k:dict(beta=v[1].tolist(),train_mse=v[0],
                                        test_mae=float(np.mean(abs(v[2]-ty)))) for k,v in models.items()}))
    return rows


if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),indent=2))
