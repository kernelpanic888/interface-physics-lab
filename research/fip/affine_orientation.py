"""Simultaneous orientation check for every archived four-preparation subset."""
import json
from itertools import combinations, product
from math import log, sqrt
from pathlib import Path
import numpy as np

root = Path(__file__).parent
def read(name):
    return json.loads((root / name).read_text())

archive = read("empirical_composition_result.json")
counts = archive["counts"]
targets = {row["word"] for row in archive["rows"]}
preps = read("fingerprint_forecast.json")["preps"]
readouts = ("", "x", "y")
coverage = {}
for group in combinations(preps, 4):
    first = group[0]
    candidates = {w[len(first):] for w in targets if w.startswith(first)}
    coverage[group] = sorted((s for s in candidates if s and all(p+s in targets for p in group)),
                             key=lambda s: (len(s), s))
words = {p+s+r for g, seq in coverage.items() for s in ["", *seq] for p in g for r in readouts}
corners = np.array(list(product([False, True], repeat=12))).reshape(-1,4,3)

def determinant(points):
    return np.linalg.det(points[..., 1:, :] - points[..., :1, :])

def measure(group, suffix):
    data = np.array([[counts[p+suffix+r] for r in readouts] for p in group])
    means = data[:,:,0] / data[:,:,1]
    eps = np.sqrt(log(40*len(words))/(2*data[:,:,1]))
    values = determinant(np.where(corners, np.minimum(1, means+eps), np.maximum(0, means-eps)))
    point = float(determinant(means))
    assert values.min()-1e-12 <= point <= values.max()+1e-12
    return dict(suffix=suffix, point=point, low=float(values.min()), high=float(values.max()))

groups = []
for group, seq in coverage.items():
    baseline = measure(group, "")
    rows = [measure(group, s) for s in seq]
    for row in rows:
        row["agree"] = row["point"] * baseline["point"] > 0
        row["certified"] = (min(row["low"],baseline["low"]) > 0 or max(row["high"],baseline["high"]) < 0)
    groups.append(dict(preps=group, baseline=baseline, rows=rows))
print(json.dumps(dict(words=len(words), groups=groups), indent=2))
