"""Audit whether any single grid gain satisfies all three anchor criteria."""
import csv
from pathlib import Path

source = Path("results/IPD-34-top-stability/candidates.csv")
with source.open() as stream:
    scores = {(r["network"],int(r["index"]),float(r["gain"])):float(r["D"])
              for r in csv.DictReader(stream)}
nets = [f"R{i}" for i in range(11,21)]
gains = (0.,.25,.375,.5,.625,.75,.875,1.)
anchors = (5,20,95)
assert set(scores)=={(n,k,g) for n in nets for k in anchors for g in gains}
rows, summary = [], []
for n in nets:
    grid = []
    for g in gains:
        weak,middle,strong = [scores[n,k,g]-scores[n,k,0.] for k in anchors]
        endpoints = min(weak,strong)>=-.02
        grid.append(dict(network=n,gain=g,weak=weak,middle=middle,strong=strong,
                         endpoints=endpoints,passed=endpoints and middle>0))
    feasible = [r for r in grid if r["passed"]]
    best = max((r for r in grid if r["endpoints"]),key=lambda r:(r["middle"],-r["gain"]))
    summary.append(dict(network=n,feasible=" ".join(str(r["gain"]) for r in feasible),
                        best_gain=best["gain"],best_middle=best["middle"],
                        middle_only=max(r["middle"] for r in grid)))
    rows.extend(grid)
out = Path("results/IPD-35-gain-feasibility")
out.mkdir(exist_ok=False)
for name,data in (("grid",rows),("summary",summary)):
    with (out/f"{name}.csv").open("x") as stream:
        writer=csv.DictWriter(stream,fieldnames=data[0])
        writer.writeheader()
        writer.writerows(data)
for r in summary:
    print(r)
print("Common:", [g for g in gains if all(r["passed"] for r in rows if r["gain"]==g)])
