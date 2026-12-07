"""Audit Zenodo Fig 5g and check ideal signed-pulse cancellation."""
import hashlib
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

path = Path(sys.argv[1])
digest = hashlib.sha256(path.read_bytes()).hexdigest()
assert digest == "b61549a3c69656b0903fd22a6ba8172a35ba97b2d8ae227902c9c1a8bd4f25f7"
with zipfile.ZipFile(path) as archive:
    def data(name):
        with archive.open("v2/Fig5/Fig5g/"+name+".csv") as stream:
            return np.loadtxt(stream, delimiter=",")
    delay = data("delay_arr")
    repeats = data("number_of_repeats_arr")
    p = data("e_state_probability_vs_Nr_and_td_mat")
assert p.shape == (len(repeats), len(delay)) and np.isfinite(p).all()
def rx(theta):
    return np.eye(2)*np.cos(theta/2)-1j*np.sin(theta/2)*np.array([[0,1],[1,0]])
errs = {}
for offset in [-2, 0, 2]:
    x = rx(np.deg2rad(90+offset))
    minus = rx(-np.deg2rad(90+offset))
    errs[offset] = float(np.max(abs(minus@minus@x@x-np.eye(2))))
assert max(errs.values()) < 1e-14
print(json.dumps(dict(sha256=digest, delay_count=len(delay), unitary_error=errs,
                      rows=[dict(repeats=int(n), minimum=min(row), maximum=max(row),
                                 span=np.ptp(row)) for n,row in zip(repeats,p)]), indent=2))
