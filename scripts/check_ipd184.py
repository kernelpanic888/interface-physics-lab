"""State-only selection, then fixed rank scoring of supported R55 records."""
import csv
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.inspect_data import digest

source=Path(sys.argv[1])
stage=sys.argv[2]
resistance=int(sys.argv[3])
assert resistance in (60,65,70,75)
out=Path(f'results/IPD-184-star-R{resistance}')
repeats=(2,3) if resistance==70 else (1,2,3)
metadata=json.loads(Path('evidence/sources/zenodo-14146078/record.json').read_text())
md5=next(f['checksum'][4:] for f in metadata['files'] if f['key']==f'R_{resistance}.zip')
targets={'weak':.2794,'middle':.8311,'strong':.9853}

def write(path,rows):
    with path.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(next(r for r in rows if r.get('status')=='ok')))
        writer.writeheader()
        writer.writerows(rows)

def read(archive,repeat,ordinal):
    path=f'R_{resistance}/Exp_{repeat}/Muestra_{ordinal}.dat'
    payload=archive.read(path)
    data=np.loadtxt(io.BytesIO(payload))
    if data.ndim!=2 or data.shape[1]!=6 or len(data)<30000 or not np.isfinite(data).all():
        raise ValueError(f'ineligible shape or nonfinite: {data.shape}')
    return data[:30000],hashlib.sha256(payload).hexdigest(),len(data)

def phase_order(y):
    spec=np.fft.rfft(y-y.mean(0),axis=0)
    power=np.median(abs(spec)**2,axis=1)
    peak=10+int(np.argmax(power[10:len(y)//4+1]))
    f=np.arange(len(spec))
    def phase(center,width):
        band=np.fft.irfft(spec*(abs(f-center)<=width)[:,None],n=len(y),axis=0)
        return np.exp(1j*np.angle(hilbert(band,axis=0)[3000:-3000:30]))
    c=abs(phase(peak,max(1,peak*20/1164)).mean(1))
    half=phase(peak/2,max(1,peak/2*10/582))
    h=abs(half.mean(1))
    q=abs((half**2).mean(1))
    return dict(peak=peak,core_order=float(c.mean()),half_first=float(h.mean()),
                half_second=float(q.mean()),gated_fraction=float(np.mean((c>=.75)&(h<=.35)&(q>=.75))))

def select(rows):
    selections=[]
    for repeat in repeats:
        for direction in ('ascent','descent'):
            group=[r for r in rows if r['repeat']==repeat and r['direction']==direction and r['status']=='ok']
            supports={}
            chosen={}
            for key,target in targets.items():
                support=[r for r in group if abs(r['core_order']-target)<=.05]
                supports[key]=[r['ordinal'] for r in support]
                chosen[key]=min(support,key=lambda r:(abs(r['core_order']-target),r['ordinal']))['ordinal'] if support else None
            a,b,c=chosen.values()
            ordered=all(v is not None for v in [a,b,c]) and (a<b<c if direction=='ascent' else a>b>c)
            selections.append(dict(repeat=repeat,direction=direction,selected=chosen,support=supports,ordered=ordered))
    return selections

if stage=='phase':
    out.mkdir(exist_ok=False)
    assert digest(source,'md5')==md5
    rows=[]
    with zipfile.ZipFile(source) as z:
        assert len(z.namelist())==4+202*len(repeats)
        assert {n for n in z.namelist() if n.endswith("/")}=={f"R_{resistance}/",*(f"R_{resistance}/Exp_{r}/" for r in (1,2,3))}
        expected={f'R_{resistance}/Exp_{r}/Muestra_{i}.dat' for r in repeats for i in range(1,203)}
        assert set(n for n in z.namelist() if not n.endswith('/'))==expected
        for repeat in repeats:
            for ordinal in range(1,203):
                row=dict(repeat=repeat,ordinal=ordinal,direction='ascent' if ordinal<=101 else 'descent',status='ok')
                try:
                    y,sha,n=read(z,repeat,ordinal)
                    row.update(sha256=sha,n_rows=n,**phase_order(y))
                except ValueError as exc:
                    row.update(status='ineligible',reason=str(exc))
                rows.append(row)
                if ordinal%50==0: print(repeat,ordinal,flush=True)
    (out/'phase.json').write_text(json.dumps(rows,indent=2)+'\n')
    (out/'selection.json').write_text(json.dumps(select(rows),indent=2)+'\n')
    (out/'archive.json').write_text(json.dumps(dict(sha256=digest(source),md5=digest(source,'md5')),indent=2)+'\n')
elif stage=='score':
    from src.topology import prediction_scores,ranking_metrics
    assert digest(source)==json.loads((out/'archive.json').read_text())['sha256']
    phase=json.loads((out/'phase.json').read_text())
    selections=json.loads((out/'selection.json').read_text())
    assert select(phase)==selections
    keys={(s['repeat'],i) for s in selections for indices in s['support'].values() for i in indices}
    rows=[]
    idx=np.triu_indices(6,1)
    with zipfile.ZipFile(source) as z:
        for repeat,ordinal in sorted(keys):
            p,=[p for p in phase if p['repeat']==repeat and p['ordinal']==ordinal]
            y,sha,n=read(z,repeat,ordinal)
            assert sha==p['sha256']
            score=prediction_scores(y[:15000],y[15000:])['conditional']
            row={**p}
            for hub in range(6):
                labels=((idx[0]==hub)|(idx[1]==hub)).astype(int)
                row[f'D_hub{hub+1}']=ranking_metrics(labels,score[idx])['auc']
            rows.append(row)
    write(out/'metrics.csv',rows)
    print('Scored',len(rows))
else:
    raise ValueError('stage must be phase or score')
