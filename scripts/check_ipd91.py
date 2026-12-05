"""Transplant phase groups between middle and strong recorded residuals."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology,unique

out=Path("results/IPD-91-phase-transplant")
out.mkdir(exist_ok=False)
inputs,rows={},[]
def track(path):
    inputs[str(path)]=digest(path)
    return path
def components(raw,net,index):
    voltage=np.array([load(track(unique(raw/net,f"ST_{index}_{rep}.dat"))) for rep in (1,3)])
    spectrum=np.fft.rfft(voltage,axis=1)
    f=np.arange(spectrum.shape[1])
    core=np.fft.irfft(spectrum*((f>=1150)&(f<=1180))[None,:,None],n=30000,axis=1)
    low=np.fft.irfft(spectrum*((f>=500)&(f<=749))[None,:,None],n=30000,axis=1)
    _,vectors=np.linalg.eigh(low[0].T@low[0])
    direction=vectors[:,-1]
    residual=low-(low@direction)[...,None]*direction
    peak=1150+np.argmax(np.sum(abs(spectrum[0,1150:1181])**2,axis=1))
    half=np.fft.irfft(np.fft.rfft(residual,axis=1)*(abs(f-peak/2)<=10)[None,:,None],n=30000,axis=1)
    other=residual-half
    energies=np.array([np.sum(x*x,axis=(1,2)) for x in (half,other)])
    added=half*np.sqrt(energies.min(axis=0)/energies[0])[:,None,None]
    phasors=np.exp(1j*np.angle(hilbert(added,axis=1)[:,3000:-3000]))
    covariance=(phasors.conj().transpose(0,2,1)@phasors/phasors.shape[1]).real
    _,vectors=np.linalg.eigh(covariance)
    groups=np.where(vectors[:,:,-1]>=0,1.,-1.)
    return core,added,covariance,groups

refs={}
for folder in ("IPD-66-half-residual","IPD-90-earlier-configurations"):
    for row in csv.DictReader(track(Path("results")/folder/"metrics.csv").open()):
        if row["condition"]=="matched_half":refs[row["network"],int(row["index"])]=float(row["D"])
for n in range(1,21):
    net=f"R{n}"
    raw=Path("data/raw/ipd90" if n<=10 else "data/raw/ipd09")
    truth,_=decode_topology(np.loadtxt(track(unique(Path("data/raw/ipd09/structure"),f"Net_{n}.dat"))))
    _,candidates=local_candidates(truth)
    comparisons=[(e,p,1/len(ps)) for e,ps in candidates.items() for p in ps]
    edges,alternatives=(tuple(np.array([x[i] for x in comparisons]).T) for i in (0,1))
    weights=np.array([x[2] for x in comparisons]);weights/=weights.sum()
    parts={i:components(raw,net,i) for i in (20,95)}
    for index,donor in ((20,95),(95,20)):
        core,added,covariance,groups=parts[index]
        other_groups=parts[donor][3]
        transplant=groups*other_groups
        transplant[ (transplant<0).sum(axis=1)>14 ] *= -1
        counts=(transplant<0).sum(axis=1)
        masks={"original":np.ones((2,28)),"transplant":transplant}
        for seed in (9101,9102,9103,9104):
            mask=np.ones((2,28))
            rng=np.random.default_rng(seed)
            for rep in (0,1):
                mask[rep,rng.choice(28,counts[rep],replace=False)]=-1
            masks[str(seed)]=mask
        power=abs(np.fft.rfft(added,axis=1))**2
        for mode,mask in masks.items():
            change=added*mask[:,None,:]
            np.testing.assert_allclose(abs(np.fft.rfft(change,axis=1))**2,power,atol=1e-10,rtol=1e-10)
            q,mse=fit_scores(*temporal_design(*(core+change)),[.01],gram=True)
            local=ranks(q[0],truth)
            if mode=="original":
                np.testing.assert_allclose(local.mean(),refs[net,index],atol=1e-12,rtol=0)
            signed=covariance*mask[:,None,:]*mask[:,:,None]
            margin=[weights@(x[edges]-x[alternatives]) for x in signed]
            np.savez_compressed(out/f"{net}-{index}-{mode}.npz",scores=q,mse=mse,ranks=local,mask=mask)
            rows.append(dict(network=net,index=index,donor=donor,mode=mode,D=local.mean(),
                             delta_D=local.mean()-refs[net,index],train_flips=int((mask[0]<0).sum()),
                             test_flips=int((mask[1]<0).sum()),train_margin=margin[0],test_margin=margin[1]))
    print(net,flush=True)
assert len(rows)==240
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
