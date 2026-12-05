"""Compare observation-limited predictors with all state variables and known dynamics."""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest

source=Path("results/IPD-72-nominal-network")
raw=Path("data/raw/ipd75")
raw.mkdir(exist_ok=False)
out=Path("results/IPD-75-full-state")
out.mkdir(exist_ok=False)
exe=raw/"circuit"
subprocess.run(["c++","-O3","-std=c++17","scripts/circuit_ipd75.cpp","-o",str(exe)],check=True)
refs={(r["network"],int(r["index"])):float(r["D"]) for r in csv.DictReader((source/"metrics.csv").open())}
rows,inputs=[],{}
for n in range(11,21):
    net=f"R{n}"
    graph=source/f"{net}-adjacency.txt"
    truth=np.loadtxt(graph)
    laplacian=truth-np.diag(truth.sum(axis=1))
    for index,k in ((1,.05),(2,.10),(6,.50),(8,1.)):
        states=[]
        for repeat in (1,3):
            name=f"{net}-{index}-{repeat}"
            init=source/f"{name}-initial.txt"
            path=raw/f"{name}.bin"
            subprocess.run([str(exe),str(graph),str(init),str(path),str(k),"4"],check=True)
            state=np.fromfile(path,dtype=np.float64).reshape(30000,28,3)
            previous=np.fromfile(Path("data/raw/ipd72")/f"{name}.bin",dtype=np.float64).reshape(30000,28)
            np.testing.assert_array_equal(state[:,:,1],previous)
            states.append(state)
            inputs[str(path)]=digest(path)
        train,test=states
        y,yt=train[:,:,1],test[:,:,1]
        a,b,c,d=temporal_design(y,yt)
        base_scores,base_mse=fit_scores(a,b,c,d,[.01],gram=True)
        base=ranks(base_scores[0],truth).mean()
        assert base==refs[net,index]
        xtrain,_,xtest,_=temporal_design(train.reshape(30000,-1),test.reshape(30000,-1))
        q,mse=fit_scores(xtrain,b,xtest,d,[.01],gram=True)
        full=ranks(q[0],truth)
        intrinsic=10000*test[:,:,0]+200*(5000000.*10000/(58000.*100000)-1)*yt
        flux=2000*k*(yt@laplacian.T)
        derivative=intrinsic+flux
        observed=derivative-intrinsic
        np.testing.assert_allclose(observed,flux,atol=1e-10)
        ytrain=train[:,:,1]
        intrinsic_train=10000*train[:,:,0]+200*(5000000.*10000/(58000.*100000)-1)*ytrain
        derivative_train=intrinsic_train+2000*k*(ytrain@laplacian.T)
        sample=np.arange(12510,17510)
        coef,_,rank,singular=np.linalg.lstsq(ytrain[sample],(derivative_train-intrinsic_train)[sample],rcond=None)
        oracle=(coef+coef.T)/2
        np.fill_diagonal(oracle,0)
        predicted=yt@coef
        oracle_rank=ranks(oracle,truth)
        np.savez_compressed(out/f"{net}-{index}.npz",base_scores=base_scores,base_mse=base_mse,
                            full_scores=q,full_mse=mse,full_ranks=full,oracle=oracle,coefficients=coef,
                            oracle_ranks=oracle_rank,singular=singular)
        rows.append(dict(network=net,index=index,K=k,baseline_D=base,full_D=full.mean(),
                         oracle_D=oracle_rank.mean(),oracle_rank=rank,condition=singular[0]/singular[-1],
                         coefficient_relative_error=np.linalg.norm(coef-2000*k*laplacian.T)/np.linalg.norm(2000*k*laplacian),
                         flux_relative_error=np.linalg.norm(predicted-flux)/np.linalg.norm(flux),
                         flux_to_intrinsic=np.linalg.norm(flux)/np.linalg.norm(intrinsic)))
    print(net,flush=True)
assert len(rows)==40
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
