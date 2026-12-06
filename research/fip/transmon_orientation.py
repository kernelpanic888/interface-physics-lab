"""FIP-64: apply the frozen rule using archived transmon counts."""
import json
import sys
from itertools import combinations, product
from pathlib import Path
import numpy as np
from scipy.stats import beta
from rudinger_counts import read_counts

root = Path(__file__).parent
digest, member, delays, counts = read_counts(Path(sys.argv[1]))
cal = delays.index(500)
preps = json.loads((root/"fingerprint_forecast.json").read_text())["preps"]
frozen = json.loads((root/"idle_orientation_design.json").read_text())
reads = ("", "x", "y")
def keys(group,s):
    return [[p+s+r for r in reads] for p in group]

def det(a):
    return np.linalg.det(a[...,1:,:]-a[...,:1,:])

def matrix(group,s,i):
    data = np.array([[counts[w][i] for w in row] for row in keys(group,s)])
    return data[:,:,0]/data.sum(axis=2)

cal_words = {p+r for p in preps for r in reads}.intersection(counts)
coverage = []
groups = []
for g in combinations(preps,4):
    missing = sorted({w for row in keys(g,"") for w in row}-counts.keys())
    coverage.append(dict(preps=g,missing=missing))
    if not missing:
        groups.append(g)
roles = {f"ion_{i}":tuple(d["preps"]) for i,d in enumerate(frozen)}
if groups:
    ranking = [abs(det(matrix(g,"",cal))) for g in groups]
    roles.update(local_largest=groups[np.argmax(ranking)], local_smallest=groups[np.argmin(ranking)])
suffixes = {}
for g in dict.fromkeys(roles.values()):
    if g in groups:
        candidates = {w[len(g[0]):] for w in counts if w.startswith(g[0])}
        suffixes[g] = sorted((s for s in candidates if s and all(w in counts for row in keys(g,s) for w in row)),
                             key=lambda s:(len(s),s))
target_words = {w for g,ss in suffixes.items() for s in ss for row in keys(g,s) for w in row}
tail = .025/(len(cal_words)+(len(delays)-1)*len(target_words))
corners = np.array(list(product([0,1],repeat=12)),dtype=bool).reshape(-1,4,3)
from functools import lru_cache
@lru_cache(None)
def bounds(w,i):
    k,m = counts[w][i]
    return (beta.ppf(tail,k,m+1) if k else 0,beta.isf(tail,k+1,m) if m else 1)

def measure(g,s,i):
    box = np.array([[bounds(w,i) for w in row] for row in keys(g,s)])
    vals = det(np.where(corners,box[:,:,1],box[:,:,0]))
    return dict(point=float(det(matrix(g,s,i))),low=float(vals.min()),high=float(vals.max()))

rows = []
for g,ss in suffixes.items():
    baseline = measure(g,"",cal)
    targets = [dict(delay=d,suffix=s,**measure(g,s,i)) for s in ss for i,d in enumerate(delays) if i!=cal]
    rows.append(dict(preps=g,baseline=baseline,targets=targets,suffixes=ss))
print(json.dumps(dict(sha256=digest,member=member,roles=roles,coverage=coverage,rows=rows,
                      delays=delays,target_cal_overlap=sorted(cal_words & target_words)),indent=2))
