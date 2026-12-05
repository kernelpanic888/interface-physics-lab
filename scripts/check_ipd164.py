import csv,json
from pathlib import Path
import numpy as np
from src.inspect_data import digest
out=Path('results/IPD-164-cross-apparatus')
paths=[out/'baseline.csv',Path('results/IPD-163-hybrid-range/metrics.csv')]
def read(p):return list(csv.DictReader(p.open()))
base,hybrid=map(read,paths);assert len(base)==448 and len(hybrid)==26
keys=('half_order','half_cos','half_negative_fraction','half_to_core_power','peak_lag1','peak_lag2','CI_50','CI_100','CI_200','mean_error','IS_0.01','IS_0.02','IS_0.05','coherent_0.01','coherent_0.02','coherent_0.05')
def mean(a,k):
 vals=[float(x[k]) for x in a if x[k]!=''];return float(np.mean(vals)) if vals else None
rows=[]
for domain,net,a in [('analog','ER',base),('analog','SW',base),('hybrid','Random',hybrid),('hybrid','SW',hybrid)]:
 actual=[x for x in a if x['domain']==domain and x['network']==net]
 for index in (5,20,95):
  z=[x for x in base if x['domain']=='measured' and x['index']==str(index)]
  tc=mean(z,'core_order')
  ss=sorted((abs(float(x['core_order'])-tc),int(x['index']),x) for x in actual)
  for n,(distance,idx,x) in enumerate(ss):
   if n and distance>.05:continue
   row=dict(domain=domain,network=net,target_index=index,target_core=tc,matched_index=idx,nearest=int(n==0),supported=int(distance<=.05),distance=distance,core_order=float(x['core_order']))
   for k in keys:row['target_'+k]=mean(z,k);row[k]=float(x[k]) if x[k]!='' else None
   rows.append(row)
with (out/'matches.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(out/'match-inputs.json').write_text(json.dumps({str(p):digest(p) for p in paths},indent=2)+'\n')
for x in rows:
 if x['nearest']:
  print(x['domain'],x['network'],x['target_index'],'index',x['matched_index'],'distance',round(x['distance'],4),'eligible',sum(y['domain']==x['domain'] and y['network']==x['network'] and y['target_index']==x['target_index'] and y['supported'] for y in rows),*[round(x[k],4) if x[k] is not None else None for k in ('half_order','half_cos','half_to_core_power','peak_lag1','peak_lag2','CI_100')])
