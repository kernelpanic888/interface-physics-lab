"""Propagate circuit-level finite-count uncertainty with shared posterior draws."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from ion_readout_transfer import read

root = Path(__file__).parent
draws = 20000
seed = 8201


def interval(values):
    valid = values[np.isfinite(values)]
    return dict(valid=len(valid), quantiles=np.quantile(valid, [.025, .5, .975]).tolist()
                if len(valid) else None)


def calculate(counts, n_values, reference, rng):
    # Index zero is the plug-in estimate, the rest are paired probability draws.
    probabilities = {}
    for length in sorted({n+i for n in [0, 1, *n_values] for i in range(5)}):
        k, total = counts["x"*length]
        probabilities[length] = np.r_[k/total, rng.beta(k+.5, total-k+.5, draws)]

    def entries(n):
        return [probabilities[n+i]-probabilities[n+i+2] for i in range(3)]

    a, b, d = entries(0)
    det0 = a*d-b*b

    def trace(n):
        x, y, z = entries(n)
        ratio = (x*z-y*y)/det0
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(ratio > 0, (x*d+z*a-2*y*b)/(2*det0*np.sqrt(ratio)), np.nan)

    with np.errstate(invalid="ignore"):
        angle = np.arccos(trace(1))
    rows = []
    differences = []
    for n, ref in zip(n_values, reference):
        obs = trace(n)
        predicted = np.cos(n*angle)
        residual = obs-predicted
        assert np.isclose(obs[0], ref["observed"])
        assert np.isclose(abs(residual[0]), ref["calibrated_error"])
        rows.append(dict(n=n, forecast=interval(predicted[1:]), residual=interval(residual[1:])))
        differences.append(abs(residual)-abs(obs))
    return dict(angle_degrees=interval(np.degrees(angle[1:])), rows=rows), np.mean(differences, axis=0)


rng = np.random.default_rng(seed)
archive = json.loads((root/"ion_readout_transfer.json").read_text())
prior = json.loads((root/"odd_transfer.json").read_text())
files = {}
scores = []
for ref in archive["rows"]:
    path = Path(sys.argv[1])/ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ref["sha256"]
    rows = prior["files"][path.name]["rows"]
    result, score = calculate(read(path, sys.maxsize), [row["n"] for row in rows], rows, rng)
    files[path.name] = result
    scores.append(score)
score = np.mean(scores, axis=0)
print(json.dumps(dict(seed=seed, draws=draws, files=files, plugin_gap=score[0],
                      posterior_gap=interval(score[1:])), indent=2, allow_nan=False))
