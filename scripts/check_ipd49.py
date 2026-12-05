"""Rescore retained fits against shared and disjoint distance-two pairs."""
import csv
import json
from pathlib import Path

import numpy as np

from src.inspect_data import digest
from src.local_geometry import local_candidates, local_rank
from src.topology import decode_topology, unique

source = Path("results/IPD-46-factorial")
structure = Path("data/raw/ipd09/structure")
out = Path("results/IPD-49-alternative-scope")
out.mkdir(exist_ok=False)
inputs = {}


def track(path):
    inputs[str(path)] = digest(path)
    return path


def score(key):
    with np.load(track(source / f"{key}.npz")) as fit:
        return fit["scores"][0]


with track(source / "metrics.csv").open() as stream:
    ref = {(r["network"], int(r["index"]), r["condition"], r["mode"]): float(r["D"])
           for r in csv.DictReader(stream)}

rows = []
for number in range(11, 21):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(structure, f"Net_{number}.dat"))))
    distance, candidates = local_candidates(truth)
    alternatives = list(zip(*np.where(np.triu(distance == 2, k=1))))
    pools = {
        "shared": candidates,
        "disjoint": {edge: [pair for pair in alternatives if not set(edge).intersection(pair)]
                     for edge in candidates},
        "all": {edge: alternatives for edge in candidates},
    }
    for edge in candidates:
        assert set(pools["shared"][edge]).isdisjoint(pools["disjoint"][edge])
        assert set(pools["shared"][edge]) | set(pools["disjoint"][edge]) == set(alternatives)
    for index in (5, 20, 95):
        models = (("baseline", "baseline"), ("core", "project_whiten"))
        matrices = [score(f"{network}-{index}-{condition}-{mode}") for condition, mode in models]
        for scope, pool in pools.items():
            ranks = np.array([[local_rank(matrix, edge, pairs) for edge, pairs in pool.items() if pairs]
                              for matrix in matrices])
            baseline, core = ranks.mean(axis=1)
            if scope == "shared":
                np.testing.assert_allclose(
                    [baseline, core],
                    [ref[network, index, condition, mode] for condition, mode in models],
                    atol=1e-12, rtol=0,
                )
            rows.append(dict(network=network, index=index, scope=scope, baseline_D=baseline,
                             core_D=core, delta_D=core-baseline,
                             comparisons=sum(len(pairs) for pairs in pool.values()),
                             edges=ranks.shape[1]))

with (out / "metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out / "inputs.json").write_text(json.dumps(inputs, indent=2) + "\n")
