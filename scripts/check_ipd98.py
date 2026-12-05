"""Transplant spatial mode energy shares at fixed total energy."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest
from src.local_geometry import local_candidates
from src.topology import decode_topology,unique

out=Path("results/IPD-98-energy-transplant")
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
    lap=np.diag(truth.sum(axis=1))-truth
    _,vectors=np.linalg.eigh(lap)
    subspaces={"graph":vectors[:,-7:]}
    for seed in (9701,9702,9703,9704):
        q,_=np.linalg.qr(np.random.default_rng(seed).normal(size=(28,7)))
        subspaces[str(seed)]=q
    parts={i:components(raw,net,i) for i in (20,95)}
    for index,donor in ((20,95),(95,20)):
        core,added,_,_=parts[index]
        donor_signal=parts[donor][1]
        total=np.sum(added**2,axis=(1,2))
        designs={"original":(added,np.full(2,np.nan),np.full(2,np.nan))}
        for mode,basis in subspaces.items():
            high=(added@basis)@basis.T
            complement=added-high
            donor_high=donor_signal@basis
            donor_fraction=np.sum(donor_high**2,axis=(1,2))/np.sum(donor_signal**2,axis=(1,2))
            fraction=np.sum(high**2,axis=(1,2))/total
            assert np.all((fraction>0)&(fraction<1)&(donor_fraction>0)&(donor_fraction<1))
            np.testing.assert_allclose(complement@basis,0,atol=1e-12)
            changed=high*np.sqrt(donor_fraction/fraction)[:,None,None]+complement*np.sqrt((1-donor_fraction)/(1-fraction))[:,None,None]
            np.testing.assert_allclose(np.sum(changed**2,axis=(1,2)),total,rtol=1e-12)
            np.testing.assert_allclose(np.sum((changed@basis)**2,axis=(1,2))/total,donor_fraction,rtol=1e-12)
            designs[mode]=(changed,fraction,donor_fraction)
        for mode,(changed,fraction,donor_fraction) in designs.items():
            q,mse=fit_scores(*temporal_design(*(core+changed)),[.01],gram=True)
            local=ranks(q[0],truth)
            if mode=="original":
                np.testing.assert_allclose(local.mean(),refs[net,index],atol=1e-12,rtol=0)
            np.savez_compressed(out/f"{net}-{index}-{mode}.npz",scores=q,mse=mse,ranks=local)
            rows.append(dict(network=net,index=index,donor=donor,mode=mode,D=local.mean(),
                             delta_D=local.mean()-refs[net,index],train_share=fraction[0],test_share=fraction[1],
                             target_train_share=donor_fraction[0],target_test_share=donor_fraction[1]))
    print(net,flush=True)
assert len(rows)==240
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
