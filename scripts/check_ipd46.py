"""Separate projection and whitening of supplementary features."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.signal import butter, sosfilt
from src.evaluate import load
from src.explanation import fit_scores, ranks, temporal_design
from src.inspect_data import digest
from src.topology import decode_topology, unique

raw = Path("data/raw/ipd09")
out = Path("results/IPD-46-factorial")
out.mkdir(exist_ok=False)
hashes, rows, local_ranks = {}, [], {}

def track(path):
    hashes[str(path)] = digest(path)
    return path


anchors = (5,20,95)
reference = {}
for mode, folder in (("unit","IPD-43-unit-scale"),("project_whiten","IPD-44-residual-features")):
    with track(Path("results")/folder/"metrics.csv").open() as stream:
        reference[mode] = {(r["network"],int(r["index"]),r["condition"]):float(r["D"])
                           for r in csv.DictReader(stream)}
for net in tuple(f"R{i}" for i in range(11,21)):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    records = np.array([[load(track(unique(raw/net,f"ST_{k}_{rep}.dat")))
                         for rep in (1,3)] for k in anchors])
    bands = {}
    train = np.arange(12510,17510)
    for name,filter_fn in (("causal",sosfilt),):
        parts = []
        for lo,hi in ((1150,1180),(500,749)):
            sos = butter(2,(lo,hi),btype="bandpass",fs=30000,output="sos")
            filtered = filter_fn(sos,records,axis=2)
            if name=="causal":
                np.testing.assert_array_equal(filtered[:,:,:20000],filter_fn(sos,records[:,:,:20000],axis=2))
            parts.append(filtered)
        core,low = parts
        ratio = np.var(low[:,0,train],axis=1)/np.var(core[:,0,train],axis=1)
        assert np.isfinite(ratio).all() and (ratio>0).all()
        low *= np.sqrt(np.median(ratio,axis=0)/ratio)[:,None,None,:]
        bands = {"core":core,"low":low,"sum":core+low,"causal":core-low}
    for i,k in enumerate(anchors):
        mixed = records[i]
        base = temporal_design(*mixed)
        train = 12510+np.arange(5000)
        test = np.arange(20,30000)
        scale = np.maximum(mixed[0].std(axis=0),1e-12)
        for condition in ("baseline","causal","core","low","sum"):
            if condition=="baseline":
                designs = {"baseline": (base[0],base[2])}
            else:
                difference = bands[condition][i]
                diff = [np.stack((difference[rep,t-1]/scale,difference[rep,t-2]/scale),axis=-1)
                        for rep,t in enumerate((train,test))]
                raw_train, raw_test = (values.reshape(-1,28,2) for values in (base[0],base[2]))
                raw_mean = raw_train.mean(axis=0)
                diff_mean = diff[0].mean(axis=0)
                x = (raw_train-raw_mean).transpose(1,0,2)
                z = (diff[0]-diff_mean).transpose(1,0,2)
                coefficients = []
                for channel in range(28):
                    coef, _, rank, _ = np.linalg.lstsq(x[channel],z[channel],rcond=None)
                    assert rank == 2
                    coefficients.append(coef)
                coefficients = np.stack(coefficients)
                heldout_raw = (raw_test-raw_mean).transpose(1,0,2)
                heldout_diff = (diff[1]-diff_mean).transpose(1,0,2)
                designs = {}
                for projected, train_block, test_block in (
                    (False,z,heldout_diff),
                    (True,z-x@coefficients,heldout_diff-heldout_raw@coefficients),
                ):
                    covariance = train_block.transpose(0,2,1)@train_block/len(train)
                    eigenvalues, vectors = np.linalg.eigh(covariance)
                    assert np.isfinite(eigenvalues).all() and (eigenvalues>0).all()
                    unit = np.eye(2)*np.diagonal(covariance,axis1=1,axis2=2)[:,None,:]**-.5
                    whiten = (vectors*eigenvalues[:,None,:]**-.5)@vectors.transpose(0,2,1)
                    for name, transform in (("unit",unit),("whiten",whiten)):
                        extra = train_block@transform
                        cov = extra.transpose(0,2,1)@extra/len(train)
                        expected = np.eye(2) if name=="whiten" else 1.
                        observed = cov if name=="whiten" else np.diagonal(cov,axis1=1,axis2=2)
                        np.testing.assert_allclose(observed,np.broadcast_to(expected,observed.shape),atol=1e-8,rtol=0)
                        if projected:
                            np.testing.assert_allclose(x.transpose(0,2,1)@extra/len(train),0.,atol=1e-8)
                        mode = f"project_{name}" if projected else name
                        designs[mode] = [np.concatenate((values,block.transpose(1,0,2)),axis=-1).reshape(len(values),-1)
                                         for values,block in ((raw_train,extra),(raw_test,test_block@transform))]
            for mode,(a,c) in designs.items():
                q,mse = fit_scores(a,base[1],c,base[3],[.01],gram=True)
                local = ranks(q[0],truth)
                d = float(local.mean())
                for ref_mode in reference if mode=="baseline" else (mode,):
                    if ref_mode in reference:
                        assert abs(d-reference[ref_mode][net,k,condition])<1e-12
                key=f"{net}-{k}-{condition}-{mode}"
                local_ranks[key]=local.tolist()
                rows.append(dict(network=net,index=k,condition=condition,mode=mode,D=d))
                np.savez_compressed(out/f"{key}.npz",scores=q,mse=mse)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(local_ranks,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
