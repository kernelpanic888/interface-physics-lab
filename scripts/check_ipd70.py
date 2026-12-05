"""Summarize simulated and observed uncoupled voltage spectra."""
import csv
import json
from pathlib import Path
import numpy as np
from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique

out=Path("results/IPD-70-circuit")
rows, inputs=[],{}

def summarize(v):
    centered=v-v.mean(axis=0)
    p=abs(np.fft.rfft(centered,axis=0))**2
    return np.sqrt(np.mean(centered**2,axis=0)),900+np.argmax(p[900:1401],axis=0),450+np.argmax(p[450:701],axis=0),p[450:701].sum(axis=0)/p[900:1401].sum(axis=0)

for path in sorted(out.glob("s*.bin")):
    values=np.fromfile(path,dtype=np.float64)
    if values.size!=90000:
        continue
    voltage=values.reshape(30000,3)
    np.savez_compressed(path.with_suffix(".npz"),voltage=voltage)
    rms,core,half,ratio=summarize(voltage[:,1])
    rows.append(dict(kind="simulation",source=path.stem,channel=1,rms=rms,core=core,half=half,ratio=ratio))
for number in range(11,21):
    net=f"R{number}"
    for repeat in (1,2,3):
        path=unique(Path("data/raw/ipd69")/net,f"ST_0_{repeat}.dat")
        inputs[str(path)]=digest(path)
        rms,core,half,ratio=summarize(load(path))
        for channel in range(28):
            rows.append(dict(kind="measurement",source=f"{net}-{repeat}",channel=channel,rms=rms[channel],core=core[channel],half=half[channel],ratio=ratio[channel]))
assert sum(row["kind"]=="measurement" for row in rows)==840
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
