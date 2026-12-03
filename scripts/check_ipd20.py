"""Localize the mixture effect and decompose the score margins."""
import csv
import json
from pathlib import Path
import numpy as np
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import EPS, decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-20-low-bands")
out.mkdir(exist_ok=False)
zones = {"L0":(0,249),"L1":(250,499),"L2":(500,749),"L3":(750,999),
         "core":(1150,1180),"other":(1000,1149),"upper":(1181,15000)}
low = ("L0","L1","L2","L3")
hashes, rows, details = {}, [], []
def track(path):
    hashes[str(path)] = digest(path)
    return path

def components(x):
    assert len(x)==30000
    spec = np.fft.rfft(x,axis=0)
    parts = {}
    for name,(lo,hi) in zones.items():
        subset = np.zeros_like(spec)
        subset[lo:hi+1] = spec[lo:hi+1]
        parts[name] = np.fft.irfft(subset,n=len(x),axis=0)
    np.testing.assert_allclose(sum(parts.values()),x,atol=1e-12,rtol=0)
    return parts

with track(Path("results/IPD-19-zones/metrics.csv")).open() as stream:
    ref={(r["network"],r["condition"]):float(r["D"]) for r in csv.DictReader(stream)}
def energy(x):
    return float(np.sum((x-x.mean(0))**2))
for net in ("R11","R12","R13","R14"):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    _, candidates = local_candidates(truth)
    matches=[(e,a,1/len(v)) for e,v in candidates.items() for a in v]
    weights=np.array([w for _,_,w in matches])
    xs=[load(track(unique(raw/net,f"ST_20_{rep}.dat"))) for rep in (1,3)]
    p=[components(x) for x in xs]
    combined = [c["core"] + sum(c[z] for z in low) for c in p]
    minimum = [min(energy(c[z]) for z in low) for c in p]
    assert min(minimum)>0
    conditions={"core": [c["core"] for c in p],"all_low":combined}
    for zone in low:
        conditions["add_"+zone]=[c["core"]+c[zone] for c in p]
        conditions["drop_"+zone]=[x-c[zone] for x,c in zip(combined,p)]
        conditions["equal_"+zone]=[c["core"]+c[zone]*np.sqrt(m/energy(c[zone])) for c,m in zip(p,minimum)]
    for name,signal in conditions.items():
        q,mse=fit_scores(*temporal_design(*signal),[.01])
        d=float(ranks(q[0],truth).mean())
        if name in ("core","all_low"):
            assert abs(d-ref[net,"core" if name=="core" else "add_low"])<1e-12
        full=np.log(np.maximum(mse[0,0],EPS))
        reduced=np.log(np.maximum(mse[1:,0],EPS))
        def terms(pair):
            i,j=pair
            return np.array([.5*(reduced[i,j]+reduced[j,i]),-.5*(full[i]+full[j])])
        margins=np.array([terms(e)-terms(a) for e,a,_ in matches])
        np.testing.assert_allclose(margins.sum(1),[q[0][e]-q[0][a] for e,a,_ in matches],atol=1e-12)
        avg=np.average(margins,weights=weights,axis=0)
        zone=name.split("_")[-1]
        zone_energy=""
        if zone in zones:
            z=p[1][zone]
            zone_energy=(minimum[1] if name.startswith("equal_") else energy(z))/energy(xs[1])
        rows.append(dict(network=net,condition=name,D=d,test_zone_energy=zone_energy,
                         reduced_margin=float(avg[0]),full_margin=float(avg[1])))
        details.extend(dict(network=net,condition=name,edge=list(map(int,e)),alternative=list(map(int,a)),
                            weight=w,reduced=float(m[0]),full=float(m[1])) for (e,a,w),m in zip(matches,margins))
        np.savez_compressed(out/f"{net}-{name}.npz",scores=q,mse=mse)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"margins.json").write_text(json.dumps(details,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
