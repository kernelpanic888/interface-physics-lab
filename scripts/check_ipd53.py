"""Measure agreement of comparison errors across evaluation repeats."""
import csv
import json
from pathlib import Path

import numpy as np

from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology, unique

folders = {
    (1, 2): "IPD-51-1-to-2", (1, 3): "IPD-44-residual-features",
    (2, 1): "IPD-52-2-to-1", (2, 3): "IPD-52-2-to-3",
    (3, 1): "IPD-50-reverse-split", (3, 2): "IPD-51-3-to-2",
}
out = Path("results/IPD-53-repeatability")
out.mkdir(exist_ok=False)
inputs = {}


def track(path):
    inputs[str(path)] = digest(path)
    return path


def weighted_correlation(x, y, weights):
    x = x - weights @ x
    y = y - weights @ y
    variance = (weights @ (x*x)) * (weights @ (y*y))
    return (weights @ (x*y)) / np.sqrt(variance) if variance > 0 else None


references = {}
for split, folder in folders.items():
    with track(Path("results") / folder / "metrics.csv").open() as stream:
        references[split] = {(r["network"], int(r["index"]), r["condition"]): float(r["D"])
                             for r in csv.DictReader(stream)}

rows = []
for number in range(11, 21):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"), f"Net_{number}.dat"))))
    _, candidates = local_candidates(truth)
    candidates = {edge: pairs for edge, pairs in candidates.items() if pairs}
    true_pairs, alternatives, weights = [], [], []
    for edge, pairs in candidates.items():
        true_pairs.extend([edge]*len(pairs))
        alternatives.extend(pairs)
        weights.extend([1/(len(candidates)*len(pairs))]*len(pairs))
    true_pairs, alternatives = (tuple(np.array(pairs).T) for pairs in (true_pairs, alternatives))
    weights = np.array(weights)
    np.testing.assert_allclose(weights.sum(), 1.)
    for index in (5, 20, 95):
        for condition in ("baseline", "core"):
            for train in (1, 2, 3):
                tests = [test for test in (1, 2, 3) if test != train]
                margins, errors = [], []
                for test in tests:
                    folder = Path("results") / folders[train, test]
                    with np.load(track(folder / f"{network}-{index}-{condition}.npz")) as fit:
                        scores = fit["scores"][0]
                    margin = scores[true_pairs] - scores[alternatives]
                    error = (margin < 0).astype(float) + .5*(margin == 0)
                    np.testing.assert_allclose(1-weights @ error,
                                               references[train,test][network,index,condition],
                                               atol=1e-12,rtol=0)
                    margins.append(margin)
                    errors.append(error)
                first, second = [weights @ error for error in errors]
                joint = weights @ (errors[0]*errors[1])
                rows.append(dict(network=network,index=index,condition=condition,train=train,
                                 first_test=tests[0],second_test=tests[1],comparisons=len(weights),
                                 first_error=first,second_error=second,joint_error=joint,
                                 excess=joint-first*second,
                                 margin_corr=weighted_correlation(*margins,weights),
                                 second_given_first=joint/first if first else None,
                                 first_given_second=joint/second if second else None))

assert len(rows) == 180
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
