"""Evaluate the frozen gain-selection rule, keeping each network out in turn."""
import csv
import json
from pathlib import Path
from statistics import mean

previous = Path("results/IPD-27-same-history")
current = Path("results/IPD-28-gain-grid")
scores = {}
for path in (previous, current):
    local_ranks = json.loads((path/"ranks.json").read_text())
    with (path/"metrics.csv").open() as stream:
        for row in csv.DictReader(stream):
            ranks = local_ranks["{network}-{index}-{gain}".format(**row)]
            value = float(row["D"])
            assert len(ranks)==42 and abs(mean(ranks)-value)<1e-12
            key = row["network"],int(row["index"]),float(row["gain"])
            assert key not in scores
            scores[key] = value

networks = ("R11","R12","R13","R14")
anchors = (5,20,95)
gains = (0.,.25,.375,.5,.625,.75,.875,1.)
assert set(scores)=={(n,k,g) for n in networks for k in anchors for g in gains}
def delta(network, anchor, gain):
    return scores[network,anchor,gain]-scores[network,anchor,0.]

rows = []
for held in networks:
    others = [n for n in networks if n!=held]
    means = {g:[mean(delta(n,k,g) for n in others) for k in anchors] for g in gains}
    feasible = [g for g,(weak,_,strong) in means.items() if min(weak,strong)>=-.02]
    selected = max(feasible,key=lambda g:(means[g][1],-g))
    weak,middle,strong = [delta(held,k,selected) for k in anchors]
    rows.append(dict(network=held,gain=selected,train_weak=means[selected][0],
                     train_middle=means[selected][1],train_strong=means[selected][2],
                     weak=weak,middle=middle,strong=strong,
                     passed=middle>0 and min(weak,strong)>=-.02))
with (current/"held-out.csv").open("x") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
for row in rows:
    print(row)
print("Held-out means:",[mean(row[key] for row in rows) for key in ("weak","middle","strong")])
