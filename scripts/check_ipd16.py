"""Measure recovery among comparisons with similar phase advantage."""
import csv
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean

out = Path("results/IPD-16-phase-matched")
out.mkdir(exist_ok=False)
data = Path("results/IPD-15-phase-pairs/pairs.json")
with Path("results/IPD-11-20261203/decomposition/pairs.csv").open() as stream:
    scores = {(r["network"],int(r["index"]),int(r["i"]),int(r["j"])):float(r["score"])
              for r in csv.DictReader(stream)}
groups = defaultdict(dict)
for r in json.loads(data.read_text()):
    if r["repeat"] == 3 and r["index"] in (20,95):
        groups[r["network"],tuple(r["edge"]),tuple(r["alternative"])][r["index"]] = r

def win(e,a):
    return float(e>a)+.5*float(e==a)

details = []
for (net,edge,alt),record in groups.items():
    row = dict(network=net,edge=edge,alternative=alt)
    for k in (20,95):
        phase = record[k]
        row[f"advantage_{k}"] = phase["alt_phase"]-phase["edge_phase"]
        row[f"reliable_{k}"] = min(phase["edge_coh"],phase["alt_coh"])>=.8
        row[f"win_{k}"] = win(scores[net,k,*edge],scores[net,k,*alt])
    details.append(row)
summary = []
for net in ("R11","R12","R13","R14"):
    full = [r for r in details if r["network"]==net]
    for tol in (None,2,5,10):
        selected = full if tol is None else [
            r for r in full if r["reliable_20"] and r["reliable_95"]
            and abs(r["advantage_20"]-r["advantage_95"]) <= tol
        ]
        edge_groups = defaultdict(list)
        for r in selected:
            edge_groups[r["edge"]].append(r)
        d = {k:mean(mean(r[f"win_{k}"] for r in group) for group in edge_groups.values())
             for k in (20,95)}
        summary.append(dict(network=net,tolerance="all" if tol is None else tol,
                            comparisons=len(selected),edges=len(edge_groups),D20=d[20],D95=d[95],
                            change=d[95]-d[20],up=sum(r["win_95"]>r["win_20"] for r in selected),
                            down=sum(r["win_95"]<r["win_20"] for r in selected)))
with Path("results/IPD-10-20261203/real/metrics.csv").open() as stream:
    baseline = {(r["network"],int(r["index"])):float(r["D"]) for r in csv.DictReader(stream)
                if r["setting"]=="baseline" and float(r["ridge"])==.01}
for r in summary:
    if r["tolerance"]=="all":
        assert all(abs(r[f"D{k}"]-baseline[r["network"],k])<1e-12 for k in (20,95))
with (out/"summary.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=summary[0])
    writer.writeheader()
    writer.writerows(summary)
(out/"comparisons.json").write_text(json.dumps(details,indent=2)+"\n")
