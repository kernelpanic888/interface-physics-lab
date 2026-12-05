import csv,json
from pathlib import Path
import numpy as np
from src.inspect_data import digest
out=Path('results/IPD-162-core-match');out.mkdir(exist_ok=False)
paths=[Path(x) for x in ('results/IPD-160-external-analog/metrics.csv','results/IPD-145-shifted-gain/phase.csv','results/IPD-145-shifted-gain/metrics.csv','results/IPD-161-symbolic/summary.csv')]
def read(p):return list(csv.DictReader(p.open()))
r,o,d,ci=map(read,paths)
def mean(rows,key):
 vals=[float(x[key]) for x in rows if x[key]!=''];return float(np.mean(vals)) if vals else None
rows=[]
for net in ('ER','SW'):
 for index in (5,20,95):
  a=[x for x in o if x['model']=='measured' and x['index']==str(index) and (x['network']=='R1' or net=='SW')]
  b=[x for x in d if x['model']=='measured' and x['index']==str(index) and (x['network']=='R1' or net=='SW')]
  tc=mean(a,'core_order');td=mean(b,'D');tm=mean(a,'half_margin')
  ext=[x for x in r if x['network']==net and x['setting']=='one_step' and x['direction']=='forward']
  assert len(ext)==101
  ds=sorted([(abs(float(x['core_order'])-tc),int(x['index'])) for x in ext])
  nearest=ds[0][1]
  for dist,i in ds:
   if i!=nearest and dist>.05:continue
   z=[x for x in r if x['network']==net and x['index']==str(i)];c=next(x for x in ci if x['network']==net and x['domain']=='external' and x['index']==str(i))
   x=dict(network=net,target_index=index,target_core=tc,target_D=td,target_half_margin=tm,matched_index=i,nearest=int(i==nearest),supported=int(dist<=.05),core_distance=dist,core_order=mean(z,'core_order'),half_margin=mean(z,'half_margin'),CI100=c['CI_100'],IS02=c['IS_0.02'],coherent02=c['coherent_0.02'])
   for setting in ('one_step','period_scaled'):x['D_'+setting]=mean([v for v in z if v['setting']==setting],'D')
   rows.append(x)
with (out/'matches.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps({str(p):digest(p) for p in paths},indent=2)+'\n')
for x in rows:
 if x['nearest']: print(x,'eligible',sum(y['network']==x['network'] and y['target_index']==x['target_index'] and y['supported'] for y in rows))
