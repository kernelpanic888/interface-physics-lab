import csv,json
from collections import defaultdict
from pathlib import Path
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-117-parent-matched/metrics.csv')
out=Path('results/IPD-118-drift');out.mkdir(exist_ok=False)
keys=('network','index','repeat','leaf','parent','mode','seed')
g=defaultdict(list)
for x in csv.DictReader(p.open()):g[tuple(x[k] for k in keys)].append(x)
rows=[]; paired=defaultdict(list)
for key,z in g.items():
 z.sort(key=lambda x:int(x['block']))
 assert [int(x['block']) for x in z]==list(range(70))
 amp=np.array([float(x['amp']) for x in z])
 local=np.digitize(amp,np.quantile(amp,[.25,.5,.75]))[:-1]
 parent=np.array([int(x['bin']) for x in z[:-1]])
 state=np.array([int(x['state']) for x in z[:-1]])
 drift=np.diff(amp)
 for a in range(4):
  for b in range(4):
   v=[]
   for sign in (-1,1):
    d=drift[(local==a)&(parent==b)&(state==sign)]
    v.append((len(d),float(np.mean(d)) if len(d) else None))
   eligible=min(v[0][0],v[1][0])>=2
   diff=v[0][1]-v[1][1] if eligible else None
   if eligible:paired[key].append(diff)
   rows.append(dict(zip(keys,key))|dict(local=a,parent_bin=b,n_opp=v[0][0],n_align=v[1][0],drift_opp=v[0][1],drift_align=v[1][1],diff=diff))
with (out/'bins.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
results=[]
for i in ('5','20','95'):
 for mode in ('measured','raw','zero_phase'):
  for rep in ('1','3'):
   n=defaultdict(list)
   for k,v in paired.items():
    if k[1]==i and k[2]==rep and k[5]==mode:n[k[0]].append(float(np.mean(v)))
   zz=[x for v in n.values() for x in v]
   m=[float(np.median(v)) for v in n.values()]
   result=dict(index=i,mode=mode,repeat=rep,records=len(zz),networks=len(n),positive=sum(x>0 for x in m),median=float(np.median(zz)) if zz else None)
   print(result);results.append(result)
(out/'summary.json').write_text(json.dumps(dict(source_sha256=digest(p),records=len(g),bins=len(rows),results=results),indent=2)+'\n')
assert len(rows)==4200*16
