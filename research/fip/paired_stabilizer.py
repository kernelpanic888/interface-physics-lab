"""Pair nominally forbidden readouts with matched no-operation entries."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from preparation_holdout import relative_matrix

SHA='e865d4209dc36fb9f2053b4d19e418b0005f620bc1d0f918cd6a7275797461e9'


def ideal_check():
    pauli=dict(X=np.array([[0,1],[1,0]]),Y=np.array([[0,-1j],[1j,0]]),Z=np.diag([1,-1]))
    for axis, targets, forbidden in [('X',['Xp'],'YZ'),('Z',['Zp','Zm'],'XY')]:
        h=np.kron(pauli['Z'],pauli[axis])
        for angle in (.5,1.5,2.5):
            u=np.cos(angle/2)*np.eye(4)-1j*np.sin(angle/2)*h
            for first in ('Xp','Yp','Zm','Zp'):
                for second in targets:
                    def state(s):
                        return (np.eye(2)+(1 if s[1]=='p' else -1)*pauli[s[0]])/2
                    rho=u@np.kron(state(first),state(second))@u.conj().T
                    for a in forbidden:
                        assert abs(np.trace(rho@np.kron(np.eye(2),pauli[a])))<1e-12


def audit(path):
    ideal_check()
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with ZipFile(path) as archive:
        file,=[f for f in archive.namelist() if '/tomographic_data_' in f and 'q3q5' in f]
        records=json.loads(archive.read(file))['process_matrices']
    ref=next(r for r in records if r['identifier']=='gram_matrix')
    rows,cols=ref['row_order'],ref['col_order']
    b=relative_matrix(ref,rows,cols)
    results=[]
    for gate,targets,observables in [('RZX',('Xp',),('IY','IZ')),('RZZ_cnot_decomp',('Zp','Zm'),('IX','IY'))]:
        for rec in sorted((r for r in records if r['identifier']==gate),key=lambda r:r['parameters']['repetitions']):
            post=relative_matrix(rec,rows,cols)
            entries=[]
            for row in observables:
                for j,col in enumerate(cols):
                    target=col[2:]
                    if target not in (*targets,'Yp'):
                        continue
                    i=rows.index(row)
                    a,z=float(b[i,j]),float(post[i,j])
                    entries.append(dict(row=row,prep=col,control=target=='Yp',baseline=a,post=z,change=z-a))
            selected=[e for e in entries if not e['control']]
            control=[e for e in entries if e['control']]
            inside=lambda x: abs(x)<=.05+1e-14
            counts=Counter(('in' if inside(e['baseline']) else 'out')+'_'+('in' if inside(e['post']) else 'out') for e in selected)
            rms=lambda group,key: float(np.sqrt(np.mean([e[key]**2 for e in group])))
            results.append(dict(gate=gate,n=int(rec['parameters']['repetitions']),entries=entries,
                                counts=counts,change_pass=sum(inside(e['change']) for e in selected),
                                rms_baseline=rms(selected,'baseline'),rms_post=rms(selected,'post'),
                                rms_change=rms(selected,'change'),control_rms_change=rms(control,'change')))
    assert [(r['n'],len(r['entries'])) for r in results]==[(n,k) for k in (16,24) for n in (1,3,5)]
    return dict(archive_sha256=SHA,source=file,results=results)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('archive',type=Path)
    print(json.dumps(audit(p.parse_args().archive),indent=2,allow_nan=False))
