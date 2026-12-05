"""Audit the full-error and deletion-error terms in the IPD-46 ranks."""
import csv
import json
from pathlib import Path

import numpy as np

from src.explanation import ranks
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import EPS, decode_topology, unique

source = Path("results/IPD-46-factorial")
structure = Path("data/raw/ipd09/structure")
out = Path("results/IPD-47-error-terms")
out.mkdir(exist_ok=False)
inputs = {}


def track(path):
    inputs[str(path)] = digest(path)
    return path


def terms(path):
    with np.load(track(path)) as fit:
        errors = np.log(np.maximum(fit["mse"][:, 0], EPS))
        return errors[0], errors[1:], fit["scores"][0]


def pair_scores(full, deletion):
    directed = deletion - full[None, :]
    scores = (directed + directed.T) / 2
    np.fill_diagonal(scores, 0)
    return scores


def mean_margin(scores, candidates):
    return float(np.mean([
        scores[edge] - np.mean([scores[pair] for pair in alternatives])
        for edge, alternatives in candidates.items() if alternatives
    ]))


with track(source / "metrics.csv").open() as stream:
    reference = list(csv.DictReader(stream))

rows = []
for number in range(11, 21):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(structure, f"Net_{number}.dat"))))
    _, candidates = local_candidates(truth)
    for index in (5, 20, 95):
        prefix = f"{network}-{index}"
        base_full, base_deletion, base_scores = terms(source / f"{prefix}-baseline-baseline.npz")
        base_d = ranks(base_scores, truth).mean()
        for row in reference:
            if row["network"] != network or int(row["index"]) != index:
                continue
            condition, mode = row["condition"], row["mode"]
            if mode == "baseline":
                full, deletion, scores = base_full, base_deletion, base_scores
            else:
                full, deletion, scores = terms(source / f"{prefix}-{condition}-{mode}.npz")
            reconstructed = pair_scores(full, deletion)
            np.testing.assert_allclose(reconstructed, scores, atol=1e-12, rtol=0)
            d = ranks(reconstructed, truth).mean()
            np.testing.assert_allclose(d, float(row["D"]), atol=1e-12, rtol=0)
            full_only = ranks(pair_scores(full, base_deletion), truth).mean()
            deletion_only = ranks(pair_scores(base_full, deletion), truth).mean()
            full_term = ((full_only - base_d) + (d - deletion_only)) / 2
            deletion_term = ((deletion_only - base_d) + (d - full_only)) / 2
            np.testing.assert_allclose(full_term + deletion_term, d - base_d, atol=1e-12, rtol=0)
            rows.append(dict(row, baseline_D=base_d, full_only_D=full_only,
                             deletion_only_D=deletion_only, delta_D=d-base_d,
                             full_term=full_term, deletion_term=deletion_term,
                             geo_mse_ratio=np.exp(np.mean(full-base_full)),
                             margin_change=mean_margin(reconstructed-base_scores, candidates),
                             deletion_margin_change=mean_margin(
                                 pair_scores(base_full, deletion)-base_scores, candidates)))

assert len(rows) == len(reference) == 510
with (out / "metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out / "inputs.json").write_text(json.dumps(inputs, indent=2) + "\n")
