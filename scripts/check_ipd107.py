"""Check exact two-state lifting conditions on the observed label patterns."""
import csv,json
from pathlib import Path
import numpy as np
from src.inspect_data import digest
from scipy.optimize import milp, Bounds, LinearConstraint
source=Path("results/IPD-106-seeded-network")
out=Path("results/IPD-107-dyad-lift")
out.mkdir(exist_ok=False)
rows,details,inputs=[],[],{}
feasibility=[]
for n in range(1,21):
    net=f"R{n}"
    graph=source/f"{net}-adjacency.txt"
    inputs[str(graph)]=digest(graph)
    a=np.loadtxt(graph);lap=np.diag(a.sum(1))-a
    eigenvalues=np.linalg.eigvalsh(lap)
    assert np.sum(abs(eigenvalues)<1e-10)==1 and a.sum(1).min()==1
    eigen_gap=np.min(abs(eigenvalues-2))
    result=milp(np.zeros(28),integrality=np.ones(28),bounds=Bounds(0,1),
                constraints=LinearConstraint(lap-2*np.eye(28),-1,-1))
    witness=None
    if result.success:
        z=np.rint(result.x).astype(int)
        np.testing.assert_array_equal((lap-2*np.eye(28))@z,-np.ones(28))
        witness=z.tolist()
    feasibility.append(dict(network=net,eigen_gap=eigen_gap,status=int(result.status),message=result.message,witness=witness))
    for repeat in (1,3):
        for mode in ("measured","random"):
            path=source/f"{net}-{repeat}-{mode}-labels.npy"
            inputs[str(path)]=digest(path);s=np.load(path)
            cross=np.sum(a*(s[:,None]!=s[None,:]),axis=1)
            np.testing.assert_array_equal(lap@s,2*cross*s)
            spread=np.std(cross)
            for k in (.10,.15,.20,.25,.435,.95):
                effective=k*cross
                distance=np.maximum(.434-effective,0)+np.maximum(effective-.435,0)
                rows.append(dict(network=net,repeat=repeat,mode=mode,K=k,cross_mean=cross.mean(),
                                 cross_sd=spread,zero_fraction=np.mean(cross==0),
                                 laplacian_residual=np.linalg.norm(lap@s-2*cross.mean()*s)/np.linalg.norm(s),
                                 exact_lift=bool(spread==0 and np.all(distance==0)),
                                 window_fraction=np.mean(distance<1e-12),mean_distance=distance.mean()))
            details.extend(dict(network=net,repeat=repeat,mode=mode,channel=i,
                                label=s[i],cross_degree=cross[i],degree=a[i].sum()) for i in range(28))
for name,records in (("metrics",rows),("nodes",details)):
    with (out/f"{name}.csv").open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0]);writer.writeheader();writer.writerows(records)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
(out/"feasibility.json").write_text(json.dumps(feasibility,indent=2)+"\n")
