"""Audit where the projected-core improvement is distributed."""
import csv
import json
from pathlib import Path

import numpy as np

from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import EPS, decode_topology, unique

source = Path("results/IPD-46-factorial")
structure = Path("data/raw/ipd09/structure")
out = Path("results/IPD-48-pair-concentration")
out.mkdir(exist_ok=False)
inputs = {}


def track(path):
    inputs[str(path)] = digest(path)
    return path


def load_fit(key):
    with np.load(track(source / f"{key}.npz")) as fit:
        deletion = np.log(np.maximum(fit["mse"][1:, 0], EPS))
        return fit["scores"][0], (deletion + deletion.T) / 2


def rank_value(margin):
    return float(margin > 0) + 0.5 * float(margin == 0)


def write_csv(name, rows):
    with (out / name).open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


with track(Path("results/IPD-47-error-terms/metrics.csv")).open() as stream:
    ref = {r["network"]: r for r in csv.DictReader(stream)
           if r["condition"] == "core" and r["mode"] == "project_whiten" and r["index"] == "20"}

pairs, edges, networks, omissions = [], [], [], []
for number in range(11, 21):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(structure, f"Net_{number}.dat"))))
    _, candidates = local_candidates(truth)
    raw, raw_deletion = load_fit(f"{network}-20-baseline-baseline")
    core, core_deletion = load_fit(f"{network}-20-core-project_whiten")
    by_edge = {}
    for edge, alternatives in candidates.items():
        if not alternatives:
            continue
        by_edge[edge] = []
        for alternative in alternatives:
            delta = rank_value(core[edge]-core[alternative])-rank_value(raw[edge]-raw[alternative])
            margin = ((core_deletion[edge]-core_deletion[alternative])
                      -(raw_deletion[edge]-raw_deletion[alternative]))
            by_edge[edge].append((alternative, delta, margin))
            pairs.append(dict(network=network, edge_i=edge[0], edge_j=edge[1],
                              alternative_i=alternative[0], alternative_j=alternative[1],
                              delta_D=delta, deletion_margin_change=margin))
    network_edges = []
    for edge, comparisons in by_edge.items():
        means = np.mean([item[1:] for item in comparisons], axis=0)
        network_edges.append(dict(network=network, edge_i=edge[0], edge_j=edge[1],
                                  comparisons=len(comparisons), delta_D=means[0],
                                  deletion_margin_change=means[1]))
    edges.extend(network_edges)
    means = {key: np.mean([r[key] for r in network_edges])
             for key in ("delta_D", "deletion_margin_change")}
    for key, value in means.items():
        np.testing.assert_allclose(value, float(ref[network][key]), atol=1e-12, rtol=0)
    networks.append(dict(network=network, **means))
    for channel in range(len(truth)):
        retained = [
            [delta for alternative, delta, _ in comparisons if channel not in alternative]
            for edge, comparisons in by_edge.items() if channel not in edge
        ]
        omissions.append(dict(network=network, omitted_channel=channel,
                              within_network_delta_D=np.mean([np.mean(v) for v in retained if v])))

gains = {r["network"]: r["delta_D"] for r in networks}
for row in omissions:
    others = [gain for name, gain in gains.items() if name != row["network"]]
    row["pooled_delta_D"] = np.mean(others + [row["within_network_delta_D"]])
for row in networks:
    row["leave_network_out_delta_D"] = np.mean([v for n,v in gains.items() if n != row["network"]])

write_csv("pairs.csv", pairs)
write_csv("edges.csv", edges)
write_csv("networks.csv", networks)
write_csv("channel-omissions.csv", omissions)
(out / "inputs.json").write_text(json.dumps(inputs, indent=2) + "\n")
