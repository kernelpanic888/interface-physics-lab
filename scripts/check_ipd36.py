"""Audit policies that adjust the gain only at the known middle anchor."""
import csv
from pathlib import Path
from statistics import mean

source = Path("results/IPD-34-top-stability/candidates.csv")
with source.open() as stream:
    scores = {(r["network"],int(r["index"]),float(r["gain"])):float(r["D"])
              for r in csv.DictReader(stream)}
nets = [f"R{i}" for i in range(11,21)]
gains = (0.,.25,.375,.5,.625,.75,.875,1.)
assert set(scores)=={(n,k,g) for n in nets for k in (5,20,95) for g in gains}
def delta(n,k,g):
    return scores[n,k,g]-scores[n,k,0.]
rows = []
for net in nets:
    train = [n for n in nets if n != net]
    chosen = max(gains,key=lambda g:(mean(delta(n,20,g) for n in train),-g))
    for rule,gain in (("fixed",.25),("exclude_one",chosen)):
        weak,middle,strong = [delta(net,k,g) for k,g in ((5,0.),(20,gain),(95,0.))]
        rows.append(dict(network=net,rule=rule,gain=gain,weak=weak,middle=middle,
                         strong=strong,passed=middle>0 and min(weak,strong)>=-.02))
out = Path("results/IPD-36-known-anchor")
out.mkdir(exist_ok=False)
with (out/"evaluation.csv").open("x") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
for rule in ("fixed","exclude_one"):
    for subset in (nets,nets[4:]):
        group = [r for r in rows if r["rule"]==rule and r["network"] in subset]
        print(rule,len(group),sum(r["passed"] for r in group),
              mean(r["middle"] for r in group),
              [(r["network"],r["gain"],round(r["middle"],4)) for r in group])
