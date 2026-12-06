"""Reconstruct the frozen bare/XX/YY mixture, propagating joint count bounds."""
import hashlib
import json
import sys
from itertools import product
from pathlib import Path
import numpy as np
from scipy.stats import beta
from halfturn_design import keys, load
from ion_readout_transfer import read

branches = ("","xx","yy")
words = sorted({w for s in branches for row in keys(s) for w in row})
files = load("halfturn_design.json")
tail = .025/(len(words)*len(files))
corners = np.array(list(product([0,1],repeat=12)),dtype=bool).reshape(-1,4,3)

def determinant(points):
    return np.linalg.det(points[...,1:,:]-points[...,:1,:])

def evaluate(table):
    p,low,high = table.transpose(2,0,1)
    extremes = determinant(np.where(corners,high,low))
    return dict(point=float(determinant(p)),low=float(extremes.min()),high=float(extremes.max()))

rows = []
for record in files:
    path = Path(sys.argv[1])/record["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==record["sha256"]
    counts = read(path,6)
    used = {w:counts[w] for w in words}
    box = {}
    for w,(k,n) in used.items():
        box[w] = (k/n,beta.ppf(tail,k,n-k+1) if k else 0,beta.isf(tail,k+1,n-k) if k<n else 1)
    tables = [np.array([[box[w] for w in row] for row in keys(s)]) for s in branches]
    results = [evaluate(t) for t in tables]
    mixture = evaluate(np.mean(tables,axis=0))
    rows.append(dict(file=path.name,counts=used,branches=dict(zip(branches,results)),mixture=mixture,
                     ratio=mixture["point"]/results[0]["point"]))
print(json.dumps(dict(distinct_file_words=len(words)*len(files),rows=rows),indent=2))
