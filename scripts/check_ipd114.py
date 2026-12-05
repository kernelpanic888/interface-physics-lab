import csv,json
from collections import defaultdict
from pathlib import Path
import numpy as np
from src.inspect_data import digest
source=Path('results/IPD-113-phase-switches/events.csv')
out=Path('results/IPD-114-residence')
out.mkdir(exist_ok=False)
keys=('network','index','repeat','leaf','parent','mode','seed')
groups=defaultdict(list)
for x in csv.DictReader(source.open()):
    groups[tuple(x[k] for k in keys)].append(x)
rows=[]
for key,events in groups.items():
    events.sort(key=lambda x:int(x['start_block']))
    for a,b in zip(events[:-1],events[1:]):
        assert a['to_state']!=b['to_state']
        lo=int(b['start_block'])-int(a['end_block'])+1
        hi=int(b['end_block'])-int(a['start_block'])+1
        assert 1<=lo<=hi<=70
        rows.append(dict(zip(keys,key))|dict(state=a['to_state'],lo=lo,hi=hi,mid=(lo+hi)/2))
with (out/'intervals.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
summary=[]
for i in ('5','20','95'):
    for mode in ('measured','raw','zero_phase'):
        z=[x for x in rows if x['index']==i and x['mode']==mode]
        med=lambda v,k: float(np.median([x[k] for x in v])) if v else None
        diffs=[]
        for n in range(1,21):
            nrows=[x for x in z if x['network']==f'R{n}']
            a=[x for x in nrows if x['state']=='1']
            b=[x for x in nrows if x['state']=='-1']
            if a and b:
                diffs.append(dict(network=f'R{n}',mid=med(b,'mid')-med(a,'mid'),conservative=med(b,'lo')-med(a,'hi')))
        a=[x for x in z if x['state']=='1'];b=[x for x in z if x['state']=='-1']
        summary.append(dict(index=i,mode=mode,aligned=len(a),opposed=len(b),aligned_medians=[med(a,k) for k in ('lo','mid','hi')],opposed_medians=[med(b,k) for k in ('lo','mid','hi')],positive_mid=sum(x['mid']>0 for x in diffs),positive_conservative=sum(x['conservative']>0 for x in diffs),networks=len(diffs),differences=diffs))
(out/'summary.json').write_text(json.dumps(dict(input_sha256=digest(source),results=summary),indent=2)+'\n')
for x in summary:
    print({k:v for k,v in x.items() if k!='differences'})
print('intervals',len(rows))
