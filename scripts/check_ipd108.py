"""Measure phase-group opposition relative to degree-matched permutations."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from scipy.sparse.csgraph import connected_components
from src.evaluate import load
from src.inspect_data import digest
from src.topology import decode_topology,unique
out=Path("results/IPD-108-phase-cuts")
out.mkdir(exist_ok=False)
rows,inputs=[],{}
def track(path):
    inputs[str(path)]=digest(path)
    return path
for n in range(1,21):
    net=f"R{n}"
    a,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    a=(a!=0).astype(int)
    degree=a.sum(axis=1)
    edges=np.array(np.where(np.triu(a,1))).T
    triangles=(a@a)[tuple(edges.T)]>0
    bridges=[]
    for i,j in edges:
        removed=a.copy();removed[i,j]=removed[j,i]=0
        bridges.append(connected_components(removed,directed=False,return_labels=False)>1)
    bridges=np.array(bridges)
    scopes={"all":np.ones(len(edges),bool),"triangle":triangles,"no_triangle":~triangles,
            "bridge":bridges,"non_bridge":~bridges}
    classes=[np.flatnonzero(degree==d) for d in np.unique(degree)]
    for index in (5,20,95):
        for repeat in (1,2,3):
            raw=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd51" if repeat==2 else "data/raw/ipd09")
            voltage=load(track(unique(raw/net,f"ST_{index}_{repeat}.dat")))
            spec=np.fft.rfft(voltage,axis=0)
            peak=1150+np.argmax(np.sum(abs(spec[1150:1181])**2,axis=1))
            band=np.fft.irfft(spec*(abs(np.arange(len(spec))-peak/2)<=10)[:,None],n=30000,axis=0)
            phase=np.exp(1j*np.angle(hilbert(band,axis=0)[3000:27000]))
            cov=(phase.conj().T@phase/len(phase)).real
            _,vec=np.linalg.eigh(cov)
            labels=np.where(vec[:,-1]>=0,1,-1)
            rng=np.random.default_rng(np.random.SeedSequence([108,n,index,repeat]))
            perm=np.tile(labels,(1000,1))
            for group in classes:
                order=np.argsort(rng.random((1000,len(group))),axis=1)
                perm[:,group]=labels[group][order]
                np.testing.assert_array_equal(np.sum(perm[:,group],axis=1),np.full(1000,labels[group].sum()))
            actual=labels[edges[:,0]]!=labels[edges[:,1]]
            null=perm[:,edges[:,0]]!=perm[:,edges[:,1]]
            for scope,mask in scopes.items():
                if not mask.any():continue
                observed=np.mean(actual[mask]);reference=null[:,mask].mean(axis=1)
                rows.append(dict(network=net,index=index,repeat=repeat,scope=scope,edges=mask.sum(),
                                 group_size=min(np.sum(labels>0),np.sum(labels<0)),
                                 moment2=np.mean(abs((phase**2).mean(axis=1))),observed=observed,
                                 null_mean=reference.mean(),delta=observed-reference.mean(),
                                 null_q025=np.quantile(reference,.025),null_q975=np.quantile(reference,.975)))
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
