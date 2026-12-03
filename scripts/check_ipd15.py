"""Compare phase angles for matched direct and distance-two pairs."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.signal import csd, welch
from src.evaluate import load
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-15-phase-pairs")
out.mkdir(exist_ok=False)
params = dict(fs=30000, nperseg=4096, noverlap=2048, window="hann")
bins = slice(158,161)
prior = json.loads(Path("results/IPD-12-spectral/pairs.json").read_text())
hashes, details, summary = {}, [], []
def track(path):
    hashes[str(path)] = digest(path)
    return path

for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    _, candidates = local_candidates(truth)
    flips = {(tuple(row["edge"]),tuple(row["alternative"])) for row in prior if row["network"]==net}
    matched = [(e,a) for e,alts in candidates.items() for a in alts]
    for rep in (1,3):
        for k in (5,20,95):
            x = load(track(unique(raw/net,f"ST_{k}_{rep}.dat")))
            f, psd = welch(x,axis=0,**params)
            assert abs(f[159]-1164.55078125)<1e-10
            power = psd[bins].sum(axis=0)
            measures = {}
            for i,j in sorted({p for pair in matched for p in pair}):
                _, cross = csd(x[:,i],x[:,j],**params)
                z = cross[bins].sum()
                angle, coh = abs(np.angle(z,deg=True)), abs(z)**2/(power[i]*power[j])
                assert 0<=angle<=180 and 0<=coh<=1+1e-10
                measures[i,j] = float(angle),float(coh)
            for e,a in matched:
                ep,ec = measures[e]
                ap,ac = measures[a]
                details.append(dict(network=net,repeat=rep,index=k,edge=list(map(int,e)),alternative=list(map(int,a)),
                                    flip=(e,a) in flips,edge_phase=ep,alt_phase=ap,edge_coh=ec,alt_coh=ac))
            for subset,pairs in (("all",matched),("flip",[p for p in matched if p in flips])):
                good = [(e,a) for e,a in pairs if min(measures[e][1],measures[a][1])>=.8]
                def gap(p):
                    return measures[p[0]][0]-measures[p[1]][0]
                by_edge = {}
                for e,a in pairs:
                    delta = gap((e,a))
                    by_edge.setdefault(e,[]).append(float(delta<0)+.5*float(delta==0))
                summary.append(dict(network=net,repeat=rep,index=k,subset=subset,total=len(pairs),reliable=len(good),
                                    edge_phase=float(np.median([measures[e][0] for e,_ in good])) if good else "",
                                    alt_phase=float(np.median([measures[a][0] for _,a in good])) if good else "",
                                    median_gap=float(np.median([gap(p) for p in good])) if good else "",
                                    unfiltered_gap=float(np.median([gap(p) for p in pairs])),
                                    phase_D=float(np.mean([np.mean(v) for v in by_edge.values()]))))
with (out/"summary.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=summary[0])
    writer.writeheader()
    writer.writerows(summary)
(out/"pairs.json").write_text(json.dumps(details,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
