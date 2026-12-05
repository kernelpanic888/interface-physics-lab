"""Evaluate the frozen projected core across distinct repeats."""
import argparse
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
parser = argparse.ArgumentParser()
parser.add_argument("train_repeat", type=int, choices=(1,2,3))
parser.add_argument("test_repeat", type=int, nargs="?", default=2, choices=(1,2,3))
args = parser.parse_args()
train_repeat, test_repeat = args.train_repeat, args.test_repeat
if train_repeat == test_repeat:
    parser.error("Training and evaluation require distinct repeats")
repeat_two = Path("data/raw/ipd51")
stage = 51 if test_repeat == 2 else 52
out = Path(f"results/IPD-{stage}-{train_repeat}-to-{test_repeat}")
out.mkdir(exist_ok=False)
hashes, rows, local_ranks = {}, [], {}

def track(path):
    hashes[str(path)] = digest(path)
    return path


anchors = (5,20,95)
for net in tuple(f"R{i}" for i in range(11,21)):
    truth,_ = decode_topology(np.loadtxt(track(unique(raw/"structure",f"Net_{net[1:]}.dat"))))
    records = np.array([[load(track(unique((repeat_two if rep==2 else raw)/net,f"ST_{k}_{rep}.dat")))
                         for rep in (train_repeat,test_repeat)] for k in anchors])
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
        for condition in ("baseline","core"):
            if condition=="baseline":
                a,c = base[0],base[2]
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
                residual = z-x@coefficients
                covariance = residual.transpose(0,2,1)@residual/len(train)
                eigenvalues, vectors = np.linalg.eigh(covariance)
                assert np.isfinite(eigenvalues).all() and (eigenvalues>0).all()
                transform = (vectors*eigenvalues[:,None,:]**-.5)@vectors.transpose(0,2,1)
                whitened = residual@transform
                heldout = ((diff[1]-diff_mean).transpose(1,0,2)
                           -(raw_test-raw_mean).transpose(1,0,2)@coefficients)@transform
                whitened_t = whitened.transpose(0,2,1)
                np.testing.assert_allclose(whitened_t@whitened/len(train),
                                           np.broadcast_to(np.eye(2),(28,2,2)),atol=1e-8,rtol=0)
                np.testing.assert_allclose(x.transpose(0,2,1)@whitened/len(train),0.,atol=1e-8)
                a,c = [np.concatenate((values,extra.transpose(1,0,2)),axis=-1).reshape(len(values),-1)
                       for values,extra in ((raw_train,whitened),(raw_test,heldout))]
            q,mse = fit_scores(a,base[1],c,base[3],[.01],gram=True)
            local = ranks(q[0],truth)
            d = float(local.mean())
            key=f"{net}-{k}-{condition}"
            local_ranks[key]=local.tolist()
            rows.append(dict(network=net,index=k,condition=condition,D=d))
            np.savez_compressed(out/f"{key}.npz",scores=q,mse=mse)
    print(net,flush=True)
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"ranks.json").write_text(json.dumps(local_ranks,indent=2)+"\n")
(out/"inputs.json").write_text(json.dumps(hashes,indent=2)+"\n")
