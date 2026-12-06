"""Direct run-2 orientation with simultaneous coordinate bounds (FIP-61)."""
import json
from math import log, sqrt
from pathlib import Path
import numpy as np

source = Path(__file__).with_name("empirical_composition_result.json")
archive = json.loads(source.read_text())
counts = archive["counts"]
targets = {row["word"] for row in archive["rows"]}
menu = ("", "x", "y")
suffixes = sorted((s for s in targets if s and all(p+s in targets for p in menu)),
                  key=lambda s: (len(s), s))
words = {p+s+r for s in ["", *suffixes] for p in menu for r in menu}

def measure(s):
    keys = [[p+s+r for r in menu] for p in menu]
    matrix = np.array([[counts[w][0]/counts[w][1] - 0.5 for w in row] for row in keys])
    errors = [[sqrt(log(2*len(words)/0.05)/(2*counts[w][1])) for w in row] for row in keys]
    sigma = float(np.linalg.svd(matrix, compute_uv=False)[-1])
    bound = float(np.linalg.norm(errors))
    return dict(suffix=s, determinant=float(np.linalg.det(matrix)), sigma_min=sigma,
                perturbation_bound=bound, certified=sigma > bound)

baseline = measure("")
rows = [measure(s) for s in suffixes]
agree = [r for r in rows if r["determinant"]*baseline["determinant"] > 0]
summary = dict(tested=len(rows), words=len(words), agree=len(agree),
               certified_agreement=sum(r["certified"] and baseline["certified"] for r in agree))
print(json.dumps(dict(summary=summary, baseline=baseline, rows=rows), indent=2))
