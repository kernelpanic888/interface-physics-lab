"""Measure half-frequency concentration and phase locking."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique

out=Path("results/IPD-64-subharmonic")
out.mkdir(exist_ok=False)
inputs, rows = {}, []


def analytic(spectrum, center, width, length):
    frequencies = np.fft.rfftfreq(length, 1/30000)
    keep = abs(frequencies-center)<=width
    return hilbert(np.fft.irfft(spectrum*keep[:,None],n=length,axis=0),axis=0)


for number in range(11,21):
    net=f"R{number}"
    for index in (5,20,95):
        for repeat in (1,2,3):
            root=Path("data/raw/ipd51" if repeat==2 else "data/raw/ipd09")
            path=unique(root/net,f"ST_{index}_{repeat}.dat")
            inputs[str(path)]=digest(path)
            voltage=load(path)
            assert voltage.shape==(30000,28)
            spectrum=np.fft.rfft(voltage,axis=0)
            power=abs(spectrum)**2
            pooled=power.sum(axis=1)
            core_peak=1150+np.argmax(pooled[1150:1181])
            low_peak=500+np.argmax(pooled[500:750])
            half=core_peak/2
            fraction=power[(np.arange(len(power))>=half-10)&(np.arange(len(power))<=half+10)].sum(axis=0)/power[500:750].sum(axis=0)
            core=analytic(spectrum,core_peak,20,len(voltage))[3000:-3000]
            core_phase=np.angle(core)
            measures=[]
            for offset in (-30,0,30):
                part=analytic(spectrum,half+offset,10,len(voltage))[3000:-3000]
                phase=2*np.angle(part)-core_phase
                measures.append(abs(np.mean(np.exp(1j*phase),axis=0)))
            for channel in range(28):
                rows.append(dict(network=net,index=index,repeat=repeat,channel=channel,
                                 core_peak=core_peak,low_peak=low_peak,half_fraction=fraction[channel],
                                 lower_lock=measures[0][channel],half_lock=measures[1][channel],
                                 upper_lock=measures[2][channel]))
assert len(rows)==2520
with (out/"metrics.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
