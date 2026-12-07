"""Cross-condition test of the frozen frequency criterion."""
import hashlib
import json
import re
import sys
import zlib
from pathlib import Path
import numpy as np

root=Path(sys.argv[1])
out=Path('results/IPD-183-frequency-transfer')
out.mkdir(exist_ok=False)
rows=[]
coverage={}
for resistance in [60,65,70,75]:
    folder=root/f'R{resistance}'
    inventory=json.loads((folder/'inventory.json').read_text())
    groups=sorted({int(m[1]) for item in inventory if (m:=re.search(r'/Exp_(\d+)/Muestra_\d+\.dat$',item['name']))})
    coverage[resistance]=dict(groups=groups,entries=len(inventory),missing=[])
    for rep in groups:
        for ordinal in [1,202]:
            full=f'R_{resistance}/Exp_{rep}/Muestra_{ordinal}.dat'
            match=[r for r in inventory if r['name']==full]
            if not match:
                coverage[resistance]['missing'].append(full)
                continue
            payload=(folder/f'Exp_{rep}-Muestra_{ordinal}.dat').read_bytes()
            entry,=match
            assert len(payload)==entry['size'] and zlib.crc32(payload)==entry['crc']
            v=np.loadtxt(folder/f'Exp_{rep}-Muestra_{ordinal}.dat')
            if v.ndim!=2 or v.shape[1]!=6 or len(v)<30000 or not np.isfinite(v).all():
                coverage[resistance]['missing'].append(full)
                continue
            for n in [30000,len(v)]:
                y=v[:n]-v[:n].mean(0)
                p=abs(np.fft.rfft(y,axis=0))**2
                fft=(10+np.argmax(p[10:n//4+1],axis=0))/n
                crossing=((y[:-1]<0)&(y[1:]>=0)).sum(0)/(n-1)
                for name,values in [('fft',fft),('crossing',crossing)]:
                    top=int(np.argmax(values))
                    ratio=values[top]/np.median(np.delete(values,top))
                    rows.append(dict(resistance=resistance,repeat=rep,ordinal=ordinal,n=n,metric=name,top=top+1,
                                     unique=bool(np.sum(values==values[top])==1),ratio=float(ratio),values=values.tolist(),
                                     sha256=hashlib.sha256(payload).hexdigest()))
def identify(r):
    tops={x['top'] for x in r}
    return next(iter(tops)) if len(tops)==1 and all(x['unique'] and 1.2<=x['ratio']<=1.9 for x in r) else None
summaries={str(k):dict(candidate=identify([x for x in rows if x['resistance']==k]),
                       n=sum(x['resistance']==k for x in rows)) for k in [60,65,70,75]}
(out/'frequency.json').write_text(json.dumps(dict(coverage=coverage,summaries=summaries,joint=identify(rows),rows=rows),indent=2)+'\n')
for k in [60,65,70,75]:
    print(k,coverage[k],summaries[str(k)])
    for metric in ['fft','crossing']:
        a=[r for r in rows if r['resistance']==k and r['metric']==metric]
        print(metric,len(a),[sum(r['top']==i for r in a) for i in range(1,7)],
              min(r['ratio'] for r in a),max(r['ratio'] for r in a))
