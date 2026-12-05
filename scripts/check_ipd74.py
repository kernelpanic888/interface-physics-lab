"""Compare matched half and complementary residuals in simulation."""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest

source=Path("results/IPD-72-nominal-network")
raw=Path("data/raw/ipd72")
fine=Path("data/raw/ipd73")
out=Path("results/IPD-74-simulated-residual")
out.mkdir(exist_ok=False)
rows,inputs=[],{}
ref={(r["network"],int(r["index"]),int(r["steps"])):float(r["D"])
     for r in csv.DictReader(Path("results/IPD-73-network-ablation/metrics.csv").open())
     if r["condition"]=="core"}
expected=json.loads(Path("results/IPD-73-network-ablation/inputs.json").read_text())
for number in range(11,21):
    net=f"R{number}"
    graph=source/f"{net}-adjacency.txt"
    truth=np.loadtxt(graph)
    inputs[str(graph)]=digest(graph)
    for index,k in ((1,.05),(2,.10),(6,.50),(8,1.)):
        for steps in (4,8):
            records=[]
            for repeat in (1,3):
                name=f"{net}-{index}-{repeat}"
                init=source/f"{name}-initial.txt"
                inputs[str(init)]=digest(init)
                path=(raw if steps==4 else fine)/f"{name}.bin"
                inputs[str(path)]=digest(path)
                assert inputs[str(path)]==expected[str(path)]
                records.append(np.fromfile(path,dtype=np.float64).reshape(30000,28))
            voltage=np.array(records)
            spectrum=np.fft.rfft(voltage,axis=1)
            peak=900+np.argmax(np.sum(abs(spectrum[0,900:1401])**2,axis=1))
            f=np.arange(spectrum.shape[1])
            core=np.fft.irfft(spectrum*(abs(f-peak)<=15)[None,:,None],n=30000,axis=1)
            low=np.fft.irfft(spectrum*((f>=450)&(f<=700))[None,:,None],n=30000,axis=1)
            _,vectors=np.linalg.eigh(low[0].T@low[0])
            direction=vectors[:,-1]
            residual=low-(low@direction)[...,None]*direction
            np.testing.assert_allclose(residual@direction,0,atol=1e-12)
            half=np.fft.irfft(np.fft.rfft(residual,axis=1)*(abs(f-peak/2)<=10)[None,:,None],n=30000,axis=1)
            other=residual-half
            energies=np.array([np.sum(x*x,axis=(1,2)) for x in (half,other)])
            assert np.all(energies>0)
            np.testing.assert_allclose(energies.sum(axis=0),np.sum(residual**2,axis=(1,2)),rtol=1e-12)
            target=energies.min(axis=0)
            matched=[x*np.sqrt(target/energy)[:,None,None] for x,energy in zip((half,other),energies)]
            for x in matched:
                np.testing.assert_allclose(np.sum(x*x,axis=(1,2)),target,rtol=1e-12)
            for condition,signal in (("core",core),("full_residual",core+residual),
                                     ("matched_half",core+matched[0]),("matched_complement",core+matched[1])):
                q,mse=fit_scores(*temporal_design(*signal),[.01],gram=True)
                local=ranks(q[0],truth)
                d=local.mean()
                if condition=="core":
                    assert d==ref[net,index,steps]
                np.savez_compressed(out/f"{net}-{index}-{steps}-{condition}.npz",scores=q,mse=mse,ranks=local)
                rows.append(dict(network=net,index=index,K=k,steps=steps,condition=condition,D=d,core_peak=peak,
                                 test_half_fraction=energies[0,1]/energies[:,1].sum(),
                                 test_matched_energy=target[1]))
    print(net,flush=True)
assert len(rows)==320
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
