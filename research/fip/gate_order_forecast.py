"""Operational table forecasts for moving a local gate across CNOT."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from zipfile import ZipFile
import numpy as np
from preparation_holdout import relative_matrix


def ideal():
    c=np.eye(4)[[0,1,3,2]]
    for gate,u in [('T',np.diag([1,np.exp(1j*np.pi/4)])),
                   ('sqrtX',np.array([[1+1j,1-1j],[1-1j,1+1j]])/2)]:
        for place,local in [('control',np.kron(u,np.eye(2))),('target',np.kron(np.eye(2),u))]:
            a,b=c@local,local@c
            # Equality of conjugation channels ignores global phase.
            equal=np.allclose(np.kron(a.conj(),a),np.kron(b.conj(),b))
            assert equal==((gate,place) in [('T','control'),('sqrtX','target')])


def run(path):
    ideal()
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest=='e865d4209dc36fb9f2053b4d19e418b0005f620bc1d0f918cd6a7275797461e9'
    results=[]
    with ZipFile(path) as archive:
        for name in sorted(k for k in archive.namelist() if '/tomographic_data_' in k):
            records=json.loads(archive.read(name))['process_matrices']
            by_id={r['identifier']:r for r in records}
            ref=by_id['gram_matrix']; rows,cols=ref['row_order'],ref['col_order']
            mat=lambda r: relative_matrix(r,rows,cols)
            base=mat(ref)
            cname,=[k for k in by_id if k.startswith('CNOT_c')]
            pair=re.fullmatch(r'CNOT_c(\d+)_t(\d+)',cname).groups()
            c=mat(by_id[cname]); keep=[i for i,k in enumerate(rows) if k!='II']
            entries=[]
            for gate in ('T','sqrtX'):
                for place,q in zip(('control','target'),pair):
                    local=mat(by_id[gate+'_q'+q])
                    first=c@np.linalg.solve(base,local)
                    second=local@np.linalg.solve(base,c)
                    delta=(first-second)[keep]
                    assert np.allclose(delta,(c@np.linalg.inv(base)@local-local@np.linalg.inv(base)@c)[keep])
                    i,j=np.unravel_index(abs(delta).argmax(),delta.shape)
                    entries.append(dict(gate=gate,place=place,rms=float(np.mean(delta**2)**.5),
                        peak=dict(row=rows[keep[i]],prep=cols[j],local_first=first[keep[i],j],
                                  cnot_first=second[keep[i],j]),
                        outside=[int((abs(b[keep])>1+1e-10).sum()) for b in (first,second)],
                        local_first=first.tolist(),cnot_first=second.tolist()))
            results.append(dict(dataset=name,gram_condition=float(np.linalg.cond(base)),rows=rows,cols=cols,
                                entries=entries))
    assert len(results)==4
    return dict(sha256=digest,sessions=results)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('archive',type=Path)
    print(json.dumps(run(p.parse_args().archive),indent=2,allow_nan=False))
