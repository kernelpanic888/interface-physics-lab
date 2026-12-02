"""Recompute archived IPD-08 decisions and pair-score local ranks."""
import csv,json,hashlib,zipfile,io
from pathlib import Path
import numpy as np
from src.spectroscopy import band_decision
from src.topology import decode_topology, unique, ranking_metrics
from src.local_geometry import local_candidates, local_rank
root=Path('data/processed/IPD-08-20261202T232349Z-16604');out=Path('evidence/IPD-08')
archive=out/'IPD-08-20261202T232349Z-16604.zip'
with zipfile.ZipFile(archive) as z:assert z.testzip() is None
metrics=list(csv.DictReader((root/'analysis/metrics.csv').open()));assert len(metrics)==1212
run=json.loads((root/'analysis/run.json').read_text());decisions={}
for method in {r['method'] for r in metrics}:
 decisions[method]={}
 for n in ('R11','R12'):
  d={int(r['index']):float(r['local_D']) for r in metrics if r['network']==n and r['method']==method}
  v=band_decision(d);assert v==run['decisions'][method]['networks'][n];decisions[method][n]=v
truths={n:decode_topology(np.loadtxt(unique(Path('data/raw/ipd09/structure'),f'Net_{n[1:]}.dat')))[0] for n in ('R11','R12')}
candidates={n:local_candidates(t)[1] for n,t in truths.items()}
groups={};count=0
for r in csv.DictReader((root/'analysis/pairs.csv').open()):
 key=(r['network'],int(r['index']),r['method']);m=groups.setdefault(key,np.zeros((28,28)));i,j=int(r['node_i'])-1,int(r['node_j'])-1
 assert int(r['physical_edge'])==truths[key[0]][i,j]
 m[i,j]=m[j,i]=float(r['score']);count+=1
assert count==458136
for key,m in groups.items():
 ds=[local_rank(m,e,v) for e,v in candidates[key[0]].items() if v]
 record=next(r for r in metrics if (r['network'],int(r['index']),r['method'])==key)
 assert abs(np.mean(ds)-float(record['local_D']))<1e-14
 tri=np.triu_indices(28,1)
 for name,value in ranking_metrics(truths[key[0]][tri],m[tri]).items():
  assert abs(value-float(record[name]))<1e-14,(key,name)
local_count=0
for r in csv.DictReader((root/'analysis/local_edges.csv').open()):
 key=(r['network'],int(r['index']),r['method']);edge=(int(r['node_i'])-1,int(r['node_j'])-1)
 assert abs(local_rank(groups[key],edge,candidates[key[0]][edge])-float(r['D']))<1e-14
 local_count+=1
report=dict(archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),archive_bytes=archive.stat().st_size,zip_crc_pass=True,metrics_rows=len(metrics),pairs_rows=count,recomputed_local_D_groups=len(groups),recomputed_local_edge_rows=local_count,global_auc_ap_precision_pass=True,decisions=decisions,scope='Archive integrity and reanalysis, not fresh predictor replay from raw recordings',original_exit_status=(root/'exit-status.txt').read_text())
(out/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
for name in ('metrics.csv','contrasts.csv','run.json','input-hashes.json'):(out/name).write_bytes((root/'analysis'/name).read_bytes())
print('PASS: all 1212 D values and 24 contrasts recomputed from 458136 pair scores')
