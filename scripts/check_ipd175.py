"""Compute transverse blocks of a balanced regular bipartite cluster orbit."""
import csv
import ctypes as C
import json
import subprocess
from pathlib import Path
import numpy as np
from src.inspect_data import digest

root=Path('results/IPD-175-collective')
root.mkdir(exist_ok=False)
library=root/'circuit.dylib'
subprocess.run(['c++','-O3','-std=c++17','-dynamiclib','scripts/circuit_ipd175.cpp','-o',str(library)],check=True)
lib=C.CDLL(str(library))
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.initialize.argtypes=[C.c_char_p,C.c_double,C.c_double]
lib.initialize.restype=C.c_int
lib.set_eta.argtypes=[C.c_double]
lib.set_eta.restype=None
lib.flow.argtypes=[C.c_double,ptr,C.c_double,C.c_int,ptr,C.c_void_p]
lib.flow.restype=C.c_int

def cycle(n):
    return np.eye(n)+np.roll(np.eye(n),1,axis=1)

graphs={'K2,2':np.ones((2,2)),'C6':cycle(3),'C8':cycle(4),
        'Q3':np.ones((4,4))-np.eye(4),'K3,3':np.ones((3,3))}
spectra={k:np.linalg.svd(a/a.sum(axis=1,keepdims=True),compute_uv=False).round(12).tolist()
         for k,a in graphs.items()}
etas=sorted({x for v in spectra.values() for x in v})
ref=Path('results/IPD-174-exchange-smooth/orbits.json')
source=json.loads(ref.read_text())
models={'rate1':('typical',58,1.),'preferred':('typical',58,.9),'rc60':('typical',60,.9),'lowdiode':('low_v',56,1.)}
inputs={str(ref):digest(ref)}
rows=[]
for name,(diode,rc,rate) in models.items():
    table=Path('results/IPD-138-smooth-diode')/f'{diode}.bin'
    inputs[str(table)]=digest(table)
    assert lib.initialize(str(table).encode(),rc,rate)==0
    for orbit in (o for o in source if o['model']==name and o['steps']==256):
        k=orbit['K']
        initial=np.array(orbit['initial'])
        period=orbit['half_period_seconds']*20000
        for eta in etas:
            lib.set_eta(eta)
            for steps in (128,256):
                final=np.empty(6)
                matrix=np.empty((6,6))
                assert lib.flow(k,initial,period,steps,final,matrix.ctypes.data_as(C.c_void_p))==0
                eig=np.linalg.eigvals(matrix)
                if eta==1:
                    old,=[o for o in source if o['model']==name and o['K']==k and o['steps']==steps]
                    baseline=np.array([complex(*v) for v in old['values']])
                    assert np.max(np.abs(np.sort_complex(eig)-np.sort_complex(baseline)))<1e-8
                    eig=np.delete(eig,np.argmin(abs(eig-1)))
                rows.append(dict(model=name,K=k,eta=eta,steps=steps,modulus=float(max(abs(eig))),
                                 eigenvalues=[[float(v.real),float(v.imag)] for v in eig]))
result=[]
for name in models:
    for k in sorted({r['K'] for r in rows}):
        for graph,spectrum in spectra.items():
            scores={s:max(r['modulus'] for r in rows if r['model']==name and r['K']==k and r['steps']==s and r['eta'] in spectrum) for s in (128,256)}
            result.append(dict(model=name,K=k,graph=graph,max128=scores[128],max256=scores[256]))
(root/'blocks.json').write_text(json.dumps(dict(spectra=spectra,inputs=inputs,rows=rows),indent=2)+'\n')
with (root/'networks.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=result[0]);writer.writeheader();writer.writerows(result)
print(len(rows),len(result))
