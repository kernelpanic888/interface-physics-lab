"""Control endpoint degree when comparing known direct and alternative pairs."""
import csv,json
from pathlib import Path
import numpy as np
from src.explanation import ranks
from src.local_geometry import local_candidates
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path("results/IPD-87-degree-matched")
out.mkdir(exist_ok=False)
inputs,rows=[],[]
def track(path):
    inputs[str(path)]=digest(path)
    return path
inputs={}
for number in range(11,21):
    net=f"R{number}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{number}.dat"))))
    degree=truth.sum(axis=1)
    _,candidates=local_candidates(truth)
    matched={}
    for edge,alternatives in candidates.items():
        keep=[]
        for pair in alternatives:
            i,=set(edge)-set(pair);j,=set(pair)-set(edge)
            if degree[i]==degree[j]:keep.append(pair)
        if keep:matched[edge]=keep
    pools={"all":{e:ps for e,ps in candidates.items() if ps},
           "eligible":{e:candidates[e] for e in matched},"matched":matched}
    for index in (5,20,95):
        with np.load(track(Path(f"results/IPD-69-full-sweep/{net}/{index}.npz"))) as fit:
            score=fit["scores"][0]
        for repeat in (1,2,3):
            for band in ("half","core"):
                with np.load(track(Path(f"results/IPD-65-phase-groups/{net}-{index}-{repeat}-{band}.npz"))) as fit:
                    cosine=fit["association"].real;negative=fit["negative"]
                for scope,pool in pools.items():
                    means=[]
                    for e,ps in pool.items():
                        v=np.array([score[e]-score[p] for p in ps])
                        means.append([np.mean((v>0)+.5*(v==0)),
                                      cosine[e]-np.mean([cosine[p] for p in ps]),
                                      negative[e]-np.mean([negative[p] for p in ps])])
                    result=np.mean(means,axis=0)
                    if scope=="all":
                        np.testing.assert_allclose(result[0],ranks(score,truth).mean(),atol=1e-12)
                    rows.append(dict(network=net,index=index,repeat=repeat,band=band,scope=scope,
                                     edges=len(pool),comparisons=sum(map(len,pool.values())),
                                     D=result[0],cosine_margin=result[1],negative_margin=result[2]))
assert len(rows)==540
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
