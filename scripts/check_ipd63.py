"""Separate direct and alternative correlation changes."""
import csv
import json
from pathlib import Path
import numpy as np
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology, unique

out = Path("results/IPD-63-association-decomposition")
out.mkdir(exist_ok=False)
inputs, rows = {}, []


def track(path):
    inputs[str(path)] = digest(path)
    return path


def scores(path):
    with np.load(track(path)) as fit:
        q = fit["scores"]
        return q if q.ndim == 2 else q[0]


with track(Path("results/IPD-62-residual-association/metrics.csv")).open() as stream:
    reference = {(r["network"],int(r["index"]),int(r["repeat"])):float(r["margin"])
                 for r in csv.DictReader(stream) if r["component"]=="residual" and r["metric"]=="signed"}

for number in range(11,21):
    net = f"R{number}"
    truth,_ = decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{number}.dat"))))
    _, candidates = local_candidates(truth)
    matches = [(edge,pair,1/len(pairs)) for edge,pairs in candidates.items() for pair in pairs]
    edges, alternatives = (tuple(np.array([m[i] for m in matches]).T) for i in (0,1))
    weights = np.array([m[2] for m in matches])
    weights /= weights.sum()
    for index in (5,20,95):
        for repeat in (2,3):
            q = scores(Path(f"results/IPD-62-residual-association/{net}-{index}-{repeat}-residual-signed.npz"))
            e,a = q[edges],q[alternatives]
            margin = weights @ (e-a)
            np.testing.assert_allclose(margin,reference[net,index,repeat],atol=1e-12,rtol=0)
            corr = None
            if repeat==3:
                folder = Path("results/IPD-59-residual-transfer")
                change = scores(folder/f"{net}-{index}-{index}.npz")-scores(folder/f"{net}-{index}-0.npz")
                x,y = e-a,change[edges]-change[alternatives]
                x,y = x-weights@x,y-weights@y
                corr = (weights@(x*y))/np.sqrt((weights@(x*x))*(weights@(y*y)))
            rows.append(dict(network=net,index=index,repeat=repeat,edge_corr=weights@e,
                             alternative_corr=weights@a,edge_negative=weights@(e<0),
                             alternative_negative=weights@(a<0),margin=margin,margin_change_corr=corr))
assert len(rows)==60
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
