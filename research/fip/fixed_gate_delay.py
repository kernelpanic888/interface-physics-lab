"""Test the archive-labelled 0.05 microsecond timing correction."""
import hashlib
import json
import pickletools
import sys
from pathlib import Path
import numpy as np
from shared_delay import fit, predict


def run(directory, fixed_time=.05):
    root=Path(__file__).parent
    prior=json.loads((root/'bias_transfer.json').read_text())
    diag=json.loads((root/'bias_transfer_diagnostic.json').read_text())
    old=json.loads((root/'shared_delay.json').read_text())
    scans=[]
    for row,receipt in zip(prior,diag):
        raw=(directory/f"Train_{row['delay']}.pkl").read_bytes()
        assert hashlib.sha256(raw).hexdigest()==receipt['sha256']
        buffers=[a for op,a,_ in pickletools.genops(raw) if op.name in ('BINBYTES','BINBYTES8')]
        assert list(map(len,buffers))==[800,1600000,800,800,800]
        x,y=[np.frombuffer(buffers[i],dtype='<f8') for i in [0,4]]
        scans.append((x,np.full(len(x),row['delay']),y))
    result=[]
    for i,(row,previous) in enumerate(zip(prior,old)):
        x,t,y=[np.concatenate([scan[j] for k,scan in enumerate(scans) if k!=i]) for j in range(3)]
        tx,ty=[np.array([p[k] for p in row['points']]) for k in ['x','observed']]
        p,n=fit(x,t,y,False,fixed_time=fixed_time)
        v=predict(p,tx,row['delay'])
        result.append(dict(delay=row['delay'],params=p.tolist(),successful_starts=n,
                           fixed_mae=float(np.mean(abs(v-ty))), predictions=v.tolist(),
                           zero_mae=previous['models']['zero_offset']['mae'],
                           free_mae=previous['models']['free_offset']['mae']))
    return result


if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),indent=2))
