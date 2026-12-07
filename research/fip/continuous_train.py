"""Refit damped rotations continuously and average clipped probability forecasts."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from ion_readout_transfer import read

root = Path(__file__).parent
rng = np.random.default_rng(8401)
train = np.arange(13)


def design(n, angle, rate):
    envelope = np.exp(-n * rate)
    phase = n * np.deg2rad(angle)
    return np.column_stack((np.ones_like(n), envelope*np.cos(phase), envelope*np.sin(phase)))


def fit(response, weights, test, free):
    target = weights * response

    def solve(params):
        angle = params[1] if free else 90.
        matrix = weights[:, None] * design(train, angle, params[0])
        coef = np.linalg.lstsq(matrix, target, rcond=None)[0]
        return matrix @ coef-target, coef

    opt = least_squares(lambda p: solve(p)[0], [.002, 90.] if free else [.002],
                        bounds=([0., 85.], [.12, 95.]) if free else ([0.], [.12]),
                        ftol=1e-12, xtol=1e-12, gtol=1e-12)
    if not opt.success:
        raise RuntimeError(opt.message)
    angle = opt.x[1] if free else 90.
    pred = design(test, angle, opt.x[0]) @ solve(opt.x)[1]
    return np.clip(pred, 0, 1), dict(angle=angle, rate=opt.x[0])


def analyze(path):
    counts = read(path, sys.maxsize)
    k, total = np.array([counts["x"*i] for i in train]).T
    test = np.array(sorted(len(w) for w in counts if not w.strip("x") and len(w)>12))
    obs = np.array([counts["x"*i][0]/counts["x"*i][1] for i in test])
    samples = rng.beta(k+.5, total-k+.5, size=(256, len(k)))
    forecasts = {"constant": np.full(len(test), sum(k)/sum(total))}
    fits, splits = {}, {}
    for name in ("free", "nominal"):
        args = np.sqrt(total), test, name=="free"
        forecasts[name], fits[name] = fit(k/total, *args)
        predictions = np.array([fit(s, *args)[0] for s in samples])
        forecasts[name+"_mean"] = predictions.mean(axis=0)
        halves = [group.mean(axis=0) for group in np.split(predictions, 2)]
        splits[name] = dict(half_mae=[np.mean(abs(obs-p)) for p in halves],
                            max_prediction_difference=np.max(abs(halves[0]-halves[1])))
    return dict(lengths=test.tolist(), observed=obs.tolist(), fits=fits, splits=splits,
                predictions={k:v.tolist() for k,v in forecasts.items()},
                mae={k:np.mean(abs(v-obs)) for k,v in forecasts.items()})


files = {}
for ref in json.loads((root/"ion_readout_transfer.json").read_text())["rows"]:
    path = Path(sys.argv[1])/ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref["sha256"]
    files[path.name] = analyze(path)
keys = next(iter(files.values()))["mae"]
print(json.dumps(dict(files=files, equal_file_mae={
    key:np.mean([f["mae"][key] for f in files.values()]) for key in keys
}), indent=2, allow_nan=False))
