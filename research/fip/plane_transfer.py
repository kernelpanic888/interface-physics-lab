"""Estimate normalized two-axis traces; keep nonphysical estimates and gaps."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from ion_readout_transfer import read

root=Path(__file__).parent
lengths=(0,1,2,3,5,8,16)
def circuit(n,p,r):
    return p+"x"*n+r
def required(n):
    return {circuit(n,p,r) for p in ("","xx","x","xxx") for r in ("","x")}
def normalized(matrix):
    det=float(np.linalg.det(matrix))
    return det,float(np.trace(matrix)/(2*np.sqrt(det))) if det>0 else None
def sample(path):
    counts=read(path,20)
    def prob(w):
        k,n=counts[w]
        return k/n
    rows=[]
    for n in lengths:
        missing=sorted(required(n)-counts.keys())
        row=dict(n=n,missing=missing,overlap=sorted(required(n)&(required(0)|required(1))))
        rows.append(row)
        if missing:
            continue
        matrix=np.array([[prob(circuit(n,a,r))-prob(circuit(n,b,r)) for a,b in (("","xx"),("x","xxx"))]
                         for r in ("","x")])
        row["D"]=matrix.tolist()
        if n==0:
            baseline=matrix
            row["condition"]=float(np.linalg.cond(matrix))
        if "D" not in rows[0] or np.linalg.matrix_rank(baseline)<2:
            continue
        row["det"],row["trace_cos"]=normalized(np.linalg.solve(baseline.T,matrix.T).T)
    c=rows[1].get("trace_cos")
    if c is not None and abs(c)<=1:
        theta=np.arccos(c)
        for row in rows[2:]:
            obs=row.get("trace_cos")
            if obs is not None:
                row["cal_error"]=float(abs(obs-np.cos(row["n"]*theta)))
                row["nom_error"]=float(abs(obs-np.cos(row["n"]*np.pi/2)))
    return rows

theta=.84
rot=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
M=np.array([[.7,.1],[.2,1.3]])
S=np.array([[1,.2],[-.1,.8]])
def test_core(core):
    return normalized(M@core@S@np.linalg.inv(M@S))[1]
assert np.isclose(test_core(.73*rot),np.cos(theta))
assert not np.isclose(test_core(np.diag([.25,.95])@rot),np.cos(theta))
files={}
for ref in json.loads((root/"ion_readout_transfer.json").read_text())["rows"]:
    path=Path(sys.argv[1])/ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref["sha256"]
    files[path.name]=sample(path)
print(json.dumps(files,indent=2))
