"""Use the paper's natural-frequency signature, independently of edge scores."""
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path
import numpy as np

source=Path(sys.argv[1])
root=Path('results/IPD-182-hub-frequency')
root.mkdir(exist_ok=False)
phase=json.loads(Path('results/IPD-181-star-state-match/phase.json').read_text())
rows=[]
with zipfile.ZipFile(source) as z:
    for repeat in (1,2,3):
        for ordinal in (1,202):
            raw=z.read(f'R_55/Exp_{repeat}/Muestra_{ordinal}.dat')
            prior,=[r for r in phase if r['repeat']==repeat and r['ordinal']==ordinal]
            assert hashlib.sha256(raw).hexdigest()==prior['sha256']
            v=np.loadtxt(io.BytesIO(raw))
            for n in [30000,len(v)]:
                y=v[:n]-v[:n].mean(0)
                p=abs(np.fft.rfft(y,axis=0))**2
                fft=(10+np.argmax(p[10:n//4+1],axis=0))/n
                crossing=((y[:-1]<0)&(y[1:]>=0)).sum(0)/(n-1)
                for name,values in [('fft',fft),('crossing',crossing)]:
                    top=int(np.argmax(values))
                    ratio=values[top]/np.median(np.delete(values,top))
                    unique=int(np.sum(values==values[top]))==1
                    rows.append(dict(repeat=repeat,ordinal=ordinal,n=n,metric=name,
                                     values=values.tolist(),top=top+1,unique=unique,ratio=float(ratio)))
tops={r['top'] for r in rows}
candidate=next(iter(tops)) if len(tops)==1 and all(r['unique'] and 1.2<=r['ratio']<=1.9 for r in rows) else None
(root/'frequency.json').write_text(json.dumps(dict(candidate=candidate,rows=rows),indent=2)+'\n')
print('candidate',candidate)
for r in rows:print(r['repeat'],r['ordinal'],r['n'],r['metric'],r['top'],round(r['ratio'],3),[round(v,5) for v in r['values']])
