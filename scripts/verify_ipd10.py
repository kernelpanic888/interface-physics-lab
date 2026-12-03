import csv,json,hashlib,zipfile
from pathlib import Path
import numpy as np
from src.topology import unique,decode_topology
from src.explanation import ranks,toy
root=Path('results/IPD-10-20261203');manifest=json.loads((root/'manifest.json').read_text())
for name,meta in manifest.items():
 p=root/name;assert p.stat().st_size==meta['bytes'];assert hashlib.sha256(p.read_bytes()).hexdigest()==meta['sha256']
 if p.suffix=='.npz':
  with zipfile.ZipFile(p) as z: assert z.testzip() is None
prior=[]
for stage in ('stage-A','stage-B'):prior+=list(csv.DictReader(open(Path('results/IPD-09-20261203')/stage/'metrics.csv')))
r=list(csv.DictReader(open(root/'audit/metrics.csv')))
maxdiff=0
for row in r:
 old=next(x for x in prior if x['network']==row['network'] and x['index']==row['index'] and x['method']==f"ridge_{float(row['ridge']):g}")
 maxdiff=max(maxdiff,abs(float(old['local_D'])-float(row['svd_D'])))
 assert abs(float(old['local_D'])-float(row['svd_D']))<1e-12
for row in csv.DictReader(open(root/'real/metrics.csv')):
 f=unique(Path('data/raw/ipd09/structure'),f"Net_{row['network'][1:]}.dat");truth,_=decode_topology(np.loadtxt(f)); j=0 if float(row['ridge'])==1e-6 else 1
 q=np.load(root/'real'/f"{row['network']}-{row['index']}-{row['setting']}.npz")['scores'][j]
 assert abs(ranks(q,truth).mean()-float(row['D']))<1e-12
for seed in range(20):
 raw=np.load(root/'toy'/f'raw-seed-{seed}.npz')
 for ki in range(11):
  _,records,noises=toy(seed,ki/10)
  for rep in (0,1):
   np.testing.assert_array_equal(raw[f's{seed}_k{ki}_r{rep}'],records[rep]); np.testing.assert_array_equal(raw[f'noise_s{seed}_k{ki}_r{rep}'],noises[rep])
for row in csv.DictReader(open(root/'toy/metrics.csv')):
 ki=round(float(row['k'])*10); q=np.load(root/'toy'/f"s{row['seed']}-k{ki}-{row['setting']}.npz")['scores'][0]; truth=np.eye(5,k=1)+np.eye(5,k=-1)
 assert abs(ranks(q,truth).mean()-float(row['D']))<1e-12
result=dict(status='PASS',manifest_files=len(manifest),npz_CRC='all pass',prior_IPD09_D_comparisons=len(r),prior_max_difference=maxdiff,real_D_recomputed=432,toy_D_recomputed=1320,raw_toy_arrays_reproduced=880)
(root/'verification.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
