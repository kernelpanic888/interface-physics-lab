"""Audit opposite-sign margins and rank pooling."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology, unique

folders = {
    (1, 2): "IPD-51-1-to-2", (1, 3): "IPD-44-residual-features",
    (2, 1): "IPD-52-2-to-1", (2, 3): "IPD-52-2-to-3",
    (3, 1): "IPD-50-reverse-split", (3, 2): "IPD-51-3-to-2",
}
out = Path("results/IPD-55-margin-asymmetry")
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

rows = []
for number in range(11, 21):
    network = f"R{number}"
    truth, _ = decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"), f"Net_{number}.dat"))))
    _, candidates = local_candidates(truth)
    candidates = {edge: pairs for edge, pairs in candidates.items() if pairs}
    true_pairs, alternatives, weights = [], [], []
    for edge, pairs in candidates.items():
        true_pairs.extend([edge]*len(pairs))
        alternatives.extend(pairs)
        weights.extend([1/(len(candidates)*len(pairs))]*len(pairs))
    true_pairs, alternatives = (tuple(np.array(pairs).T) for pairs in (true_pairs, alternatives))
    weights = np.array(weights)
    np.testing.assert_allclose(weights.sum(), 1.)
    for index in (5, 20, 95):
        for condition in ("baseline", "core"):
            for train in (1, 2, 3):
                tests = [test for test in (1, 2, 3) if test != train]
                margins, errors, rank_margins = [], [], []
                for test in tests:
                    folder = Path("results") / folders[train, test]
                    with np.load(track(folder / f"{network}-{index}-{condition}.npz")) as fit:
                        scores = fit["scores"][0]
                    margin = scores[true_pairs] - scores[alternatives]
                    error = (margin < 0).astype(float) + .5*(margin == 0)
                    np.testing.assert_allclose(1-weights @ error,
                                               references[train,test][network,index,condition],
                                               atol=1e-12,rtol=0)
                    margins.append(margin)
                    errors.append(error)
                    upper = np.triu_indices(len(scores),1)
                    ranks = np.zeros_like(scores)
                    ranks[upper] = rankdata(scores[upper])/len(upper[0])
                    ranks += ranks.T
                    rank_margins.append(ranks[true_pairs] - ranks[alternatives])
                pooled = np.mean(margins,axis=0)
                separate_d = 1 - weights @ np.mean(errors,axis=0)
                pooled_d = weights @ ((pooled>0) + .5*(pooled==0))
                rank_pooled = np.mean(rank_margins,axis=0)
                rank_d = weights @ ((rank_pooled>0) + .5*(rank_pooled==0))
                opposite = ((margins[0]<0)&(margins[1]>0)) | ((margins[0]>0)&(margins[1]<0))
                positive_wins = weights @ (opposite & (pooled>0))
                negative_wins = weights @ (opposite & (pooled<0))
                tie_input = (margins[0]==0) | (margins[1]==0)
                contribution = ((pooled>0) + .5*(pooled==0)) - (1-np.mean(errors,axis=0))
                tie_contribution = weights @ (tie_input*contribution)
                np.testing.assert_allclose(.5*(positive_wins-negative_wins)+tie_contribution,
                                           pooled_d-separate_d,atol=1e-12,rtol=0)
                a,b = (margin[opposite] for margin in margins)
                selected = weights[opposite]
                log_ratio = selected @ (np.log(np.maximum(a,b))-np.log(-np.minimum(a,b)))
                rows.append(dict(network=network,index=index,condition=condition,train=train,
                                 discordance=selected.sum(),positive_wins=positive_wins,
                                 negative_wins=negative_wins,tie_contribution=tie_contribution,
                                 log_ratio=log_ratio/selected.sum() if selected.size else None,
                                 raw_delta=pooled_d-separate_d,rank_delta=rank_d-separate_d))

assert len(rows) == 180
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
