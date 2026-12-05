"""Map the nominal master stability curve onto all graph eigenmodes."""
import csv,json
from pathlib import Path
import numpy as np
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path("results/IPD-99-master-stability")
source=out/"exponents.csv"
rows=list(csv.DictReader(source.open()))
inputs={str(source):digest(source)}
grid=np.arange(121)/10
curves={}
for steps in (4,8):
    for seed in range(3):
        r=[x for x in rows if int(x["steps"])==steps and int(x["seed"])==seed]
        np.testing.assert_allclose([float(x["s"]) for x in r],grid)
        v=np.array([float(x["exponent"]) for x in r])
        np.testing.assert_allclose(v,[(float(x["first_half"])+float(x["second_half"]))/2 for x in r],rtol=1e-12)
        curves[steps,seed]=v
assert len(rows)==726
modes=[]
for n in range(1,21):
    graph=unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat")
    inputs[str(graph)]=digest(graph)
    truth,_=decode_topology(np.loadtxt(graph))
    eigen=np.linalg.eigvalsh(np.diag(truth.sum(axis=1))-truth)
    for coupling in (.05,.10,.20,.95):
        for steps in (4,8):
            for seed in range(3):
                for j in range(1,28):
                    s=coupling*eigen[j]
                    assert 0<=s<=grid[-1]
                    modes.append(dict(network=f"R{n}",K=coupling,steps=steps,seed=seed,
                                      mode=j,eigenvalue=eigen[j],s=s,
                                      exponent=np.interp(s,grid,curves[steps,seed])))
with (out/"graph-modes.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=modes[0]);writer.writeheader();writer.writerows(modes)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
