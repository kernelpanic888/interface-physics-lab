"""Seed measured phase groups into the nominal network and examine persistence."""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology,unique
out=Path("results/IPD-106-seeded-network")
out.mkdir(exist_ok=False)
raw=Path("data/raw/ipd106")
raw.mkdir(exist_ok=False)
exe=raw/"circuit"
subprocess.run(["c++","-O3","-std=c++17","scripts/circuit_ipd72.cpp","-o",str(exe)],check=True)
orb=Path("results/IPD-103-refined-branch/orbits.json")
seed_orbit=np.array(next(r["initial"] for r in json.loads(orb.read_text()) if r["K"]==.435)).reshape(2,3)
inputs={str(orb):digest(orb)}
rows,phase_rows=[],[]
def track(path):
    inputs[str(path)]=digest(path)
    return path
def phase(voltage,lo,hi):
    spectrum=np.fft.rfft(voltage,axis=0)
    peak=lo+np.argmax(np.sum(abs(spectrum[lo:hi+1])**2,axis=1))
    masked=spectrum*(abs(np.arange(len(spectrum))-peak/2)<=10)[:,None]
    x=np.fft.irfft(masked,n=30000,axis=0)
    p=np.exp(1j*np.angle(hilbert(x,axis=0)[3000:27000]))
    q=(p.conj().T@p/len(p)).real
    _,vectors=np.linalg.eigh(q)
    group=np.where(vectors[:,-1]>=0,1,-1)
    return p,q,group
def write(name,records):
    with (out/name).open("w") as stream:
        w=csv.DictWriter(stream,fieldnames=records[0]);w.writeheader();w.writerows(records)
for n in range(1,21):
    net=f"R{n}"
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    graph=out/f"{net}-adjacency.txt";np.savetxt(graph,truth,fmt="%d")
    lap=np.diag(truth.sum(axis=1))-truth
    _,vec=np.linalg.eigh(lap)
    _,cand=local_candidates(truth)
    matches=[(e,a,1/len(ps)) for e,ps in cand.items() for a in ps]
    edges,alternatives=(tuple(np.array([m[i] for m in matches]).T) for i in (0,1))
    weights=np.array([m[2] for m in matches]);weights/=weights.sum()
    initial={}
    for repeat in (1,3):
        root=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd09")
        real=load(track(unique(root/net,f"ST_20_{repeat}.dat")))
        _,q,groups=phase(real,1150,1180)
        rng=np.random.default_rng(np.random.SeedSequence([106,n,repeat]))
        random=rng.permutation(groups)
        perturb=rng.normal(size=(28,3));perturb*=1e-4/np.linalg.norm(perturb,axis=1)[:,None]
        for mode,labels in (("measured",groups),("random",random)):
            v=seed_orbit[(labels<0).astype(int)]+perturb
            init=out/f"{net}-{repeat}-{mode}-initial.txt";np.savetxt(init,v,fmt="%.17g")
            initial[repeat,mode]=(init,labels)
            np.save(out/f"{net}-{repeat}-{mode}-labels.npy",labels)
    for i,k in enumerate((.10,.15,.20,.25,.435,.95)):
        for mode in ("measured","random"):
            voltages=[]
            for repeat in (1,3):
                init,labels=initial[repeat,mode]
                path=raw/f"{net}-{i}-{repeat}-{mode}.bin"
                subprocess.run([str(exe),str(graph),str(init),str(path),str(k),"8"],check=True)
                y=np.fromfile(path,dtype=np.float64).reshape(30000,28)
                inputs[str(path)]=digest(path)
                voltages.append(y)
                p,q,group=phase(y,900,1400)
                margin=weights@(q[edges]-q[alternatives])
                high=np.mean(np.sum(abs(p@vec[:,-7:])**2,axis=1))/28
                phase_rows.append(dict(network=net,index=i,K=k,repeat=repeat,mode=mode,half_margin=margin,
                                       moment1=np.mean(abs(p.mean(axis=1))),moment2=np.mean(abs((p**2).mean(axis=1))),
                                       high_share=high,group_agreement=max(np.mean(group==labels),np.mean(group!=labels))))
            q,mse=fit_scores(*temporal_design(*voltages),[.01],gram=True)
            local=ranks(q[0],truth)
            np.savez_compressed(out/f"{net}-{i}-{mode}.npz",scores=q,mse=mse,ranks=local)
            rows.append(dict(network=net,index=i,K=k,mode=mode,D=local.mean()))
    write("metrics.csv",rows);write("phase.csv",phase_rows)
    (out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
    print(net,flush=True)
assert len(rows)==240 and len(phase_rows)==480
