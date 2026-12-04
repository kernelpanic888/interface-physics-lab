"""Gate forecast-error selection by blockwise score stability."""
import csv
import json
from pathlib import Path
from statistics import mean

import numpy as np
from scipy.stats import spearmanr
from itertools import combinations
from src.explanation import fit_scores
from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-32-selection")
out.mkdir(exist_ok=False)
anchors = (5,20,95)
networks = ("R17","R18","R19","R20")
gains = (0.,.25,.375,.5,.625,.75,.875,1.)
train = np.arange(12510,17510)
valid = np.arange(18000,23000)
assert not set(train).intersection(valid-2)
hashes, errors, chosen = {}, [], {}
blocks = (np.arange(2500,7500),np.arange(10500,12500),np.arange(24500,29500))
tri = np.triu_indices(28,1)
block_scores = {}
for net in networks:
    records = [unique(raw/net,f"ST_{k}_1.dat") for k in anchors]
    hashes.update({str(p):digest(p) for p in records})
    spectra = np.array([np.fft.rfft(load(p),axis=0) for p in records])
    assert spectra.shape == (3,15001,28)
    core = np.zeros_like(spectra)
    core[:,1150:1181] = spectra[:,1150:1181]
    low = np.zeros_like(spectra)
    low[:,500:750] = spectra[:,500:750]
    ratios = (abs(low)**2).sum(axis=1)/(abs(core)**2).sum(axis=1)
    low *= np.sqrt(np.median(ratios,axis=0)/ratios)[:,None,:]
    summed = np.fft.irfft(core+low,n=30000,axis=1)
    difference = np.fft.irfft(core-low,n=30000,axis=1)
    for i,k in enumerate(anchors):
        scale = np.maximum(summed[i].std(axis=0),1e-12)
        response = summed[i]/scale
        contrast = difference[i]/scale
        y = response[train]
        ym = y.mean(axis=0)
        objectives = {}
        for gain in gains:
            def features(t):
                return np.stack((response[t-1],response[t-2],
                                 gain*contrast[t-1],gain*contrast[t-2]),axis=-1).reshape(len(t),-1)
            a = features(train)
            am = a.mean(axis=0)
            a -= am
            w = np.linalg.solve(a.T@a/len(a)+.01*np.eye(a.shape[1]),a.T@(y-ym)/len(a))
            residual = response[valid]-ym-(features(valid)-am)@w
            loss = float(np.mean(residual**2))
            assert np.isfinite(loss)
            rankings = []
            for t in blocks:
                q,_ = fit_scores(a,y-ym,features(t)-am,response[t]-ym,[.01],gram=True)
                rankings.append(q[0][tri])
            block_scores[f"{net}-{k}-{gain}"] = np.array(rankings)
            correlations = [float(spearmanr(u,v).statistic) for u,v in combinations(rankings,2)]
            stability = mean(correlations)
            assert np.isfinite(stability)
            objectives[gain] = (loss,stability)
            errors.append(dict(network=net,index=k,gain=gain,validation_mse=loss,stability=stability,
                               correlation_12=correlations[0],correlation_13=correlations[1],correlation_23=correlations[2]))
        feasible = [g for g in gains if objectives[g][1]>=objectives[0.][1]]
        chosen[net,k] = min(feasible,key=lambda g:(objectives[g][0],g))
    print(net,flush=True)

def write(name,rows):
    with (out/name).open("x") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

write("validation.csv",errors)
np.savez_compressed(out/"block-scores.npz",**block_scores)
write("selected.csv",[dict(network=n,index=k,gain=g) for (n,k),g in chosen.items()])

(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
