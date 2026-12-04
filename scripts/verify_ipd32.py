"""Audit the prospective selection and report the fixed holdout criterion."""
import csv
import json
from pathlib import Path
from statistics import mean

import numpy as np
from scipy.stats import rankdata

selection = Path("results/IPD-32-selection")
holdout = Path("results/IPD-32-holdout")

def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))

def condition(row):
    return row["network"],int(row["index"])

validation = read(selection/"validation.csv")
choices = {condition(row): float(row["gain"]) for row in read(selection/"selected.csv")}
assert len(validation)==96 and len(choices)==12
with np.load(selection/"block-scores.npz") as archive:
    assert len(archive.files)==96
    for row in validation:
        scores = archive["{network}-{index}-{gain}".format(**row)]
        correlation = np.corrcoef(rankdata(scores,axis=1))
        assert abs(correlation[np.triu_indices(3,1)].mean()-float(row["stability"]))<1e-12
for key,gain in choices.items():
    candidates = [r for r in validation if condition(r)==key]
    assert len(candidates)==8
    floor = float(next(r["stability"] for r in candidates if float(r["gain"])==0))
    allowed = [r for r in candidates if float(r["stability"])>=floor]
    best = min(allowed,key=lambda r:(float(r["validation_mse"]),float(r["gain"])))
    assert float(best["gain"])==gain

ranks = json.loads((holdout/"ranks.json").read_text())
results = {}
for row in read(holdout/"metrics.csv"):
    values = ranks["{network}-{index}-{gain}".format(**row)]
    d = float(row["D"])
    assert len(values)==42 and abs(mean(values)-d)<1e-12
    results[condition(row),float(row["gain"])] = d
assert set(results)=={(key,gain) for key,chosen in choices.items() for gain in (0.,chosen)}
rows = []
for net in ("R17","R18","R19","R20"):
    weak,middle,strong = [results[(net,index),choices[net,index]]-results[(net,index),0.]
                          for index in (5,20,95)]
    rows.append(dict(network=net,weak=weak,middle=middle,strong=strong,
                     passed=middle>0 and min(weak,strong)>=-.02))
with (holdout/"evaluation.csv").open("x") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
print(rows)
print("Overall pass:",all(row["passed"] for row in rows))
