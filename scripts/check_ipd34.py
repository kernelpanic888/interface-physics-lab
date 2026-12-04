"""Replay topology-free selection with top-decile block overlap."""
import csv
from itertools import combinations
from pathlib import Path
from statistics import mean

import numpy as np

def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))

def key(row):
    return row["network"], int(row["index"]), float(row["gain"])

scores = {}
for directory in ("IPD-27-same-history","IPD-28-gain-grid","IPD-33-failure-audit"):
    for row in read(Path("results")/directory/"metrics.csv"):
        assert key(row) not in scores
        scores[key(row)] = float(row["D"])

candidates, evaluations = [], []
for directory in ("IPD-30-stability","IPD-31-selection","IPD-32-selection"):
    path = Path("results")/directory
    rows = read(path/"validation.csv")
    choices = {key(row)[:2]:float(row["gain"]) for row in read(path/"selected.csv")}
    grouped = {k:[] for k in choices}
    with np.load(path/"block-scores.npz") as archive:
        for row in rows:
            k = key(row)
            values = archive[f"{k[0]}-{k[1]}-{k[2]}"]
            assert values.shape==(3,378) and np.isfinite(values).all()
            tops = [set(np.argsort(-block,kind="stable")[:38]) for block in values]
            overlap = sum(len(a&b) for a,b in combinations(tops,2))
            item = dict(network=k[0],index=k[1],gain=k[2],mse=float(row["validation_mse"]),
                        spearman=float(row["stability"]),overlap_count=overlap,D=scores[k])
            candidates.append(item)
            grouped[k[:2]].append(item)
    for (net,index), items in grouped.items():
        assert len(items)==8
        baseline = next(r for r in items if r["gain"]==0)
        for metric in ("spearman","overlap_count"):
            allowed = [r for r in items if r[metric]>=baseline[metric]]
            selected = min(allowed,key=lambda r:(r["mse"],r["gain"]))
            if metric=="spearman":
                assert selected["gain"]==choices[net,index]
            evaluations.append(dict(network=net,index=index,rule=metric,gain=selected["gain"],
                                    delta=selected["D"]-baseline["D"]))
out=Path("results/IPD-34-top-stability")
out.mkdir(exist_ok=False)
assert len(candidates)==240 and len(evaluations)==60
for name,rows in (("candidates",candidates),("evaluation",evaluations)):
    with (out/f"{name}.csv").open("x") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
for rule in ("spearman","overlap_count"):
    rows = [r for r in evaluations if r["rule"]==rule]
    for net in sorted({r["network"] for r in rows}):
        vals = {r["index"]:r["delta"] for r in rows if r["network"]==net}
        print(rule,net,[round(vals[k],4) for k in (5,20,95)],
              vals[20]>0 and min(vals[5],vals[95])>=-.02)
