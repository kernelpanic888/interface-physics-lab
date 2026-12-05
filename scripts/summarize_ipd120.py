import csv,numpy as np
from collections import defaultdict
from pathlib import Path
p=Path('results/IPD-120-occupancy')
r=list(csv.DictReader((p/'blocks.csv').open())); assert len(r)==22680
g=defaultdict(list)
for x in r:
 assert float(x['opposed'])+float(x['aligned'])<=1.00000001
 g[tuple(x[k] for k in ('index','center','bw','repeat','network','mode'))].append(float(x['opposed'])-float(x['aligned']))
rows=[]
for i in ('5','20','95'):
 for c in ('575','582','590'):
  for bw in ('5','10','20'):
   for rep in ('1','3'):
    m=np.array([np.median(g[i,c,bw,rep,f'R{n}','measured']) for n in range(1,21)])
    s=np.array([np.median(g[i,c,bw,rep,f'R{n}','raw']) for n in range(1,21)])
    rows.append(dict(index=i,center=c,bw=bw,repeat=rep,measured=float(np.median(m)),nominal=float(np.median(s)),difference=float(np.median(m-s)),positive=int(sum(m>s)),measured_pos=int(sum(m>0)),nominal_pos=int(sum(s>0))))
with (p/'summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
