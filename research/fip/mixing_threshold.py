"""Estimate crossings and bound at least one root by simultaneous sign tests."""
import json
from itertools import product
from pathlib import Path
import numpy as np
from scipy.stats import beta
from halfturn_design import keys

root = Path(__file__).parent
archive = json.loads((root/"halfturn_mix.json").read_text())
tail = .025/archive["distinct_file_words"]
corners = np.array(list(product([0,1],repeat=12)),dtype=bool).reshape(-1,4,3)

def det(points):
    return np.linalg.det(points[...,1:,:]-points[...,:1,:])

def analyze(row):
    boxes = {}
    for w,(k,n) in row["counts"].items():
        boxes[w] = (k/n,beta.ppf(tail,k,n-k+1) if k else 0,beta.isf(tail,k+1,n-k) if k<n else 1)
    bare,x,y = [np.array([[boxes[w] for w in line] for line in keys(s)]) for s in ("","xx","yy")]
    start = (x+y)/2
    step = bare-start
    coefficients = np.zeros(4)
    for mask in product((False,True),repeat=3):
        points = np.where(mask,step[:,:,0],start[:,:,0])
        coefficients[sum(mask)] += det(points)
    poly = np.polynomial.Polynomial(coefficients)
    assert np.isclose(poly(1/3),row["mixture"]["point"])
    baseline = row["branches"][""]
    assert np.isclose(poly(1),baseline["point"])
    roots = []
    for z in poly.roots():
        if abs(z.imag)<1e-10 and 0<=z.real<=1:
            deriv = poly.deriv()(z.real)/poly(1)
            roots.append(dict(p=float(z.real),relative_slope=float(deriv)))
    grid = []
    for j in range(200,401):
        p = j/600
        points = start+p*step
        vals = det(np.where(corners,points[:,:,2],points[:,:,1]))
        grid.append(dict(p=p,low=float(vals.min()),high=float(vals.max())))
    left = [r["p"] for r in grid if r["p"]<=.5 and r["low"]>0]
    right = [r["p"] for r in grid if r["p"]>=.5 and r["high"]<0]
    return dict(file=row["file"],coefficients=coefficients.tolist(),bare=poly(1),roots=roots,
                bracket=[max(left),min(right)] if left and right else None,grid=grid)

print(json.dumps([analyze(r) for r in archive["rows"]],indent=2))
