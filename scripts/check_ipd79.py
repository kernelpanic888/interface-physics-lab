"""Compare nominal-model voltage waveforms with measured voltage."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.signal import savgol_filter
from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique
out=Path("results/IPD-79-waveform-audit")
out.mkdir(exist_ok=False)
inputs,rows={},[]
dt=1/30000
b=200*(5000000.*10000/(58000.*100000)-1)*dt
threshold=.7+(0.7+9)*10000/68000
sim=[]
for n in range(11,21):
    for rep in (1,3):
        path=Path("data/raw/ipd72")/f"R{n}-0-{rep}.bin"
        voltage=np.fromfile(path,dtype=np.float64).reshape(30000,28)
        sim.extend(voltage.std(axis=0))
target=np.median(sim)
def summary(voltage,kind,net,index,repeat):
    centered=voltage-voltage.mean(axis=0)
    scale=centered.std(axis=0)
    for name,v in (("raw",voltage),("rms",centered/scale*target),("negative_rms",-centered/scale*target)):
        derivative=savgol_filter(v,9,6,deriv=1,axis=0)
        proxy=(derivative-b*v)/(10000*dt)
        selected=maximum_filter1d(proxy,9,axis=0)<threshold
        for channel in range(28):
            value=v[:,channel]; p=proxy[:,channel]
            rms=value.std()
            rows.append(dict(kind=kind,network=net,index=index,repeat=repeat,channel=channel,transform=name,
                             mean=value.mean(),rms=rms,skew=np.mean(((value-value.mean())/rms)**3),
                             q01=np.quantile(value,.01),q99=np.quantile(value,.99),
                             derivative_rms=derivative[:,channel].std()/rms,
                             proxy_q01=np.quantile(p,.01),proxy_q99=np.quantile(p,.99),
                             proxy_max=p.max(),inactive=selected[12510:17510,channel].mean()))
for n in range(11,21):
    net=f"R{n}"
    for measured,simulated in ((0,0),(5,1),(20,2),(95,8)):
        for rep in (1,3):
            path=unique(Path("data/raw/ipd69")/net,f"ST_{measured}_{rep}.dat")
            inputs[str(path)]=digest(path)
            summary(load(path),"measured",net,measured,rep)
            path=Path("data/raw/ipd72")/f"{net}-{simulated}-{rep}.bin"
            inputs[str(path)]=digest(path)
            summary(np.fromfile(path,dtype=np.float64).reshape(30000,28),"simulated",net,measured,rep)
assert len(rows)==13440
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
(out/"target.json").write_text(json.dumps({"simulated_uncoupled_median_rms":target},indent=2)+"\n")
