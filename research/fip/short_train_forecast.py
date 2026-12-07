"""Fit short pulse trains, score held-out lengths, and propagate count uncertainty."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from ion_readout_transfer import read

root = Path(__file__).parent
rates = np.r_[0, np.geomspace(.0001, .12, 19)]
angles = np.linspace(85, 95, 101)
draws = 200
rng = np.random.default_rng(8301)


def design(n, angle, rate):
    phase = np.deg2rad(angle[:, None]) * n
    envelope = np.exp(-rate[:, None] * n)
    return np.stack((np.ones_like(phase), envelope*np.cos(phase),
                     envelope*np.sin(phase)), axis=-1)


def fit(train, test, weights, response, angle_grid):
    """Fit all draws sharing a grid, selecting each draw's own minimum."""
    angle, rate = (v.ravel() for v in np.meshgrid(angle_grid, rates))
    X = design(train, angle, rate) * weights[None, :, None]
    y = response * weights[:, None]
    coef = np.linalg.pinv(X) @ y
    residual = X @ coef - y
    best = np.argmin(np.sum(residual**2, axis=1), axis=0)
    chosen = coef[best, :, np.arange(len(best))]
    pred = np.einsum("dtp,dp->td", design(test, angle[best], rate[best]), chosen)
    return pred, angle[best], rate[best]


def analyze(path):
    counts = read(path, sys.maxsize)
    n = np.array(sorted(len(w) for w in counts if not w.strip("x")))
    k, total = np.array([counts["x"*i] for i in n]).T
    p = np.column_stack((k/total, rng.beta(k[:, None]+.5, (total-k)[:, None]+.5,
                                           size=(len(n), draws))))
    short = n <= 12
    assert np.array_equal(n[short], np.arange(13))
    args = n[short], n[~short], np.sqrt(total[short]), p[short]
    models = {name: fit(*args, grid) for name, grid in
              (("multi", angles), ("nominal", [90]))}
    v = p[:4]-p[2:6]
    det0 = v[0]*v[2]-v[1]**2
    det1 = v[1]*v[3]-v[2]**2
    with np.errstate(invalid="ignore", divide="ignore"):
        theta = np.rad2deg(np.arccos((v[0]*v[3]-v[1]*v[2]) /
                                     (2*det0*np.sqrt(det1/det0))))
    one = []
    for j, t in enumerate(theta):
        if np.isfinite(t):
            one.append(fit(*args[:3], args[3][:, j:j+1], [t]))
        else:
            one.append((np.full((sum(~short), 1), np.nan), [np.nan], [np.nan]))
    models["one"] = tuple(np.concatenate(parts, axis=-1) for parts in zip(*one))
    scores, record = {}, {}
    for name, (pred, angle, rate) in models.items():
        clipped = np.clip(pred, 0, 1)
        scores[name] = np.mean(abs(clipped-p[~short]), axis=0)
        record[name] = dict(angle=float(angle[0]), rate=rate[0], mae=scores[name][0],
                            clipped=int(np.sum(pred[:, 0] != clipped[:, 0])),
                            predictions=clipped[:, 0].tolist())
    return dict(models=record, lengths=n[~short].tolist(), observed=p[~short, 0].tolist(),
                undefined_angle_draws=int(np.sum(~np.isfinite(theta[1:])))), scores


results, scores = {}, []
for ref in json.loads((root/"ion_readout_transfer.json").read_text())["rows"]:
    path = Path(sys.argv[1])/ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ref["sha256"]
    results[path.name], row = analyze(path)
    scores.append(row)
avg = {key: np.mean([s[key] for s in scores], axis=0) for key in scores[0]}
gaps = {}
for key in ("nominal", "one"):
    diff = (avg["multi"]-avg[key])[1:]
    gaps[key] = dict(valid=int(np.isfinite(diff).sum()),
                     interval=np.nanquantile(diff, [.025, .5, .975]).tolist())
print(json.dumps(dict(files=results, mae={k: v[0] for k, v in avg.items()},
                      multi_minus_control=gaps), indent=2, allow_nan=False))
