"""Repeat simulated coupling anchors at a finer integration step and ablate the half band."""
import csv,json,subprocess
from pathlib import Path
import numpy as np
from src.explanation import fit_scores,ranks,temporal_design
from src.inspect_data import digest

source=Path("results/IPD-72-nominal-network")
raw=Path("data/raw/ipd72")
fine=Path("data/raw/ipd73")
fine.mkdir(exist_ok=False)
out=Path("results/IPD-73-network-ablation")
out.mkdir(exist_ok=False)
rows,inputs=[],{}
ref={(r["network"],int(r["index"])):float(r["D"]) for r in csv.DictReader((source/"metrics.csv").open())}
expected=json.loads((source/"inputs.json").read_text())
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
                if steps==8:
                    subprocess.run([str(raw/"circuit"),str(graph),str(init),str(path),str(k),"8"],check=True)
                inputs[str(path)]=digest(path)
                if steps==4:
                    assert inputs[str(path)]==expected[str(path)]
                records.append(np.fromfile(path,dtype=np.float64).reshape(30000,28))
            voltage=np.array(records)
            spectrum=np.fft.rfft(voltage,axis=1)
            peak=900+np.argmax(np.sum(abs(spectrum[0,900:1401])**2,axis=1))
            f=np.arange(spectrum.shape[1])
            core=np.fft.irfft(spectrum*(abs(f-peak)<=15)[None,:,None],n=30000,axis=1)
            half=np.fft.irfft(spectrum*(abs(f-peak/2)<=10)[None,:,None],n=30000,axis=1)
            remainder=voltage-core-half
            np.testing.assert_allclose(core+half+remainder,voltage,atol=1e-12)
            for condition,signal in (("raw",voltage),("core",core),("core_half",core+half),("no_half",voltage-half)):
                q,mse=fit_scores(*temporal_design(*signal),[.01],gram=True)
                local=ranks(q[0],truth)
                d=local.mean()
                if steps==4 and condition=="raw":
                    assert d==ref[net,index]
                np.savez_compressed(out/f"{net}-{index}-{steps}-{condition}.npz",scores=q,mse=mse,ranks=local)
                rows.append(dict(network=net,index=index,K=k,steps=steps,condition=condition,D=d,core_peak=peak,
                                 test_half_power=np.sum(half[1]**2)/np.sum(voltage[1]**2)))
    print(net,flush=True)
assert len(rows)==320
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
