"""Descriptive zero-coupling candidate identifiability and repeat stability."""
import csv,json
from pathlib import Path
from collections import Counter
import numpy as np
from src.inspect_data import digest
p=Path('results/IPD-152-zero-calibration')
out=Path('results/IPD-158-identifiability');out.mkdir(exist_ok=False)
a=list(csv.DictReader((p/'observed.csv').open()));s=list(csv.DictReader((p/'states.csv').open()))
assert len(a)==560 and len(s)==75
features=('lag1','lag2','frequency','rms','period_cv')
def target(rep,nets):
 z=[x for x in a if x['repeat']==str(rep) and x['network'] in nets]
 return np.mean([[float(x[k]) for k in features] for x in z],axis=0)
nets=[f'R{n}' for n in range(11,21)]
X=np.array([[float(x[k]) for k in features] for x in s]);target1=target(1,nets);target3=target(3,nets)
sep=np.linalg.norm(target1[:2]-target3[:2]);netsep=np.mean([np.linalg.norm(target(1,[n])[:2]-target(3,[n])[:2]) for n in nets])
rows=[];winners=[]
def compare(label,t):
 d=np.linalg.norm(X[:,:2]-t[:2],axis=1);order=np.argsort(d,kind='stable')
 for rank,j in enumerate(order,1):
  q=s[j];rows.append(dict(target=label,rank=rank,diode=q['diode'],RC=q['RC'],zrate=q['zrate'],distance=d[j],delta_best=d[j]-d[order[0]],within_pooled_repeat=int(d[j]-d[order[0]]<=sep),within_mean_network_repeat=int(d[j]-d[order[0]]<=netsep),**{k+'_signed_error':X[j,i]-t[i] for i,k in enumerate(features)}))
 winners.append(rows[-75])
compare('pooled_repeat1',target1);compare('pooled_repeat3',target3)
for net in nets:
 compare('LOO_'+net,target(1,[n for n in nets if n!=net]))
 for rep in (1,3):compare(f'{net}_rep{rep}',target(rep,[net]))
with (out/'rankings.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
with (out/'winners.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=winners[0]);w.writeheader();w.writerows(winners)
(out/'tolerance.json').write_text(json.dumps(dict(pooled_repeat_separation=float(sep),mean_network_repeat_separation=float(netsep),target1=target1.tolist(),target3=target3.tolist()),indent=2)+'\n')
(out/'inputs.json').write_text(json.dumps({str(p/x):digest(p/x) for x in ('observed.csv','states.csv')},indent=2)+'\n')
print('targets repeat separation',sep,netsep)
z=[x for x in rows if x['target']=='pooled_repeat1']
for x in z[:12]:print(x['rank'],x['diode'],x['RC'],x['zrate'],x['distance'],x['within_pooled_repeat'],x['within_mean_network_repeat'])
print('counts tolerances',sum(x['within_pooled_repeat'] for x in z),sum(x['within_mean_network_repeat'] for x in z))
for group,ww in [('pooled',winners[:2]),('LOO',[x for x in winners if x['target'].startswith('LOO')]),('per graph',[x for x in winners if '_rep' in x['target'] and not x['target'].startswith('pooled')])]:
 print(group,Counter((x['diode'],x['RC'],x['zrate']) for x in ww))
assert len(rows)==2400 and len(winners)==32
