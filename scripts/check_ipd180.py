"""Fixed first-window D and phase readout on the external star network."""
import csv
import json
from pathlib import Path
import re
import sys
import zlib
import numpy as np
from scipy.signal import hilbert
from src.inspect_data import digest
from src.topology import prediction_scores,ranking_metrics

root=Path(sys.argv[1])
out=Path('results/IPD-180-external-star')
out.mkdir(exist_ok=False)
inventory=json.loads((root/'R55-directory.json').read_text())
rows=[]
inputs={}
for rep in (1,2,3):
    for ordinal in (1,6,21,96,202,197,182,107):
        path=root/f'Exp_{rep}-Muestra_{ordinal}.dat'
        entry,=[r for r in inventory if r['name']==f'R_55/Exp_{rep}/Muestra_{ordinal}.dat']
        assert path.stat().st_size==entry['size'] and zlib.crc32(path.read_bytes())==entry['crc']
        inputs[path.name]=digest(path)
        data=np.loadtxt(path)
        row=dict(repeat=rep,ordinal=ordinal,n_rows=data.shape[0],n_cols=data.shape[1],status='ok')
        if data.shape[1]!=6 or len(data)<30000 or not np.isfinite(data).all():
            row['status']='ineligible';rows.append(row);continue
        y=data[:30000]
        score=prediction_scores(y[:15000],y[15000:])['conditional']
        idx=np.triu_indices(6,1)
        for hub in range(6):
            labels=((idx[0]==hub)|(idx[1]==hub)).astype(int)
            row[f'D_hub{hub+1}']=ranking_metrics(labels,score[idx])['auc']
        spec=np.fft.rfft(y-y.mean(0),axis=0)
        power=np.median(abs(spec)**2,axis=1)
        peak=10+int(np.argmax(power[10:len(y)//4+1]))
        f=np.arange(len(spec))
        def phase(center,width):
            filtered=np.fft.irfft(spec*(abs(f-center)<=width)[:,None],n=len(y),axis=0)
            return np.exp(1j*np.angle(hilbert(filtered,axis=0)[3000:-3000:30]))
        core=phase(peak,max(1,peak*20/1164))
        half=phase(peak/2,max(1,peak/2*10/582))
        c=abs(core.mean(1));h=abs(half.mean(1));q=abs((half**2).mean(1))
        row.update(peak=peak,core_order=float(c.mean()),half_first=float(h.mean()),half_second=float(q.mean()),
                   gated_fraction=float(np.mean((c>=.75)&(h<=.35)&(q>=.75))))
        rows.append(row)
assert len(rows)==24
fields=list(next(r for r in rows if r['status']=='ok'))
with (out/'metrics.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
(out/'inventory.json').write_text(json.dumps(inventory,indent=2)+'\n')
