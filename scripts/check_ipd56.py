"""Compare one and multiple common-neighbor alternatives within each direct edge."""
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
out = Path("results/IPD-56-common-neighbors")
out.mkdir(exist_ok=False)
inputs = {}


def track(path):
    inputs[str(path)] = digest(path)
    return path


references = {}
for split, folder in folders.items():
    with track(Path("results") / folder / "metrics.csv").open() as stream:
        references[split] = {(r["network"], int(r["index"]), r["condition"]): float(r["D"])
                             for r in csv.DictReader(stream)}

rows, coverage = [], []
for number in range(11,21):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"), f"Net_{number}.dat"))))
    _, candidates = local_candidates(truth)
    adjacency = (truth!=0).astype(int)
    common = adjacency @ adjacency
    groups = {}
    for edge, pairs in candidates.items():
        if pairs:
            groups[edge] = tuple(np.array([p for p in pairs if (common[p]>1)==multi],
                                          dtype=int).reshape(-1,2).T for multi in (False,True))
    matched = {edge for edge,(one,multi) in groups.items() if one[0].size and multi[0].size}
    coverage.append(dict(network=network,edges=len(groups),matched_edges=len(matched),
                         one=sum(g[0][0].size for g in groups.values()),
                         multiple=sum(g[1][0].size for g in groups.values())))
    for index in (5,20,95):
        for condition in ("baseline","core"):
            for (train,test),folder in folders.items():
                with np.load(track(Path("results")/folder/f"{network}-{index}-{condition}.npz")) as fit:
                    scores = fit["scores"][0]
                overall, paired = [], []
                for edge, strata in groups.items():
                    margins = [scores[edge]-scores[tuple(indices)] for indices in strata]
                    values = [(m>0)+.5*(m==0) for m in margins]
                    overall.append(np.concatenate(values).mean())
                    if edge in matched:
                        paired.append([values[0].mean(),values[1].mean(),margins[0].mean(),margins[1].mean()])
                np.testing.assert_allclose(np.mean(overall),references[train,test][network,index,condition],
                                           atol=1e-12,rtol=0)
                one,multi,margin_one,margin_multi = np.mean(paired,axis=0) if paired else [None]*4
                rows.append(dict(network=network,index=index,condition=condition,train=train,test=test,
                                 matched_edges=len(paired),D_one=one,D_multiple=multi,
                                 margin_one=margin_one,margin_multiple=margin_multi))
assert len(rows)==360
with (out/"coverage.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=coverage[0])
    writer.writeheader()
    writer.writerows(coverage)
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
