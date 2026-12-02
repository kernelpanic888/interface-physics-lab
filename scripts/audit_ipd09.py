"""Validate complete coverage, canonical replay and numerical identities."""
import csv,json,sys
from pathlib import Path
p=Path(sys.argv[1]);prov=json.load(open(p/'provenance.json'));rows=list(csv.DictReader((p/'metrics.csv').open()));n=len(prov['networks']);assert len(rows)==n*10*12
assert len({(r['network'],r['index'],r['method']) for r in rows})==len(rows)
v=json.load(open(p/'numerical-verification.json'));assert max(r['svd_max_prediction_difference'] for r in v)<1e-7;assert max(r['gram_mse_max_difference'] for r in v)<1e-9
report={'coverage_pass':True,'metrics_rows':len(rows),'numerical_verification_pass':True,'canonical_replay_max_error':None,'input_hash_replay':None}
if set(prov['networks'])=={'R11','R12'}:
 old=list(csv.DictReader(open('evidence/IPD-08/metrics.csv')));errors=[]
 for r in rows:
  if r['method']=='ridge_0.01':
   orig=next(o for o in old if o['network']==r['network'] and o['index']==r['index'] and o['method']=='conditional');errors.append(abs(float(r['local_D'])-float(orig['local_D'])))
 assert max(errors)<1e-14;report['canonical_replay_max_error']=max(errors)
 hashes=json.load(open('evidence/IPD-08/input-hashes.json'));compared=0
 for path,h in prov['inputs'].items():
  pp=Path(path)
  if 'structure' in pp.parts:continue
  net=next(n for n in ('R11','R12') if n in pp.parts)
  matches=[v for k,v in hashes.items() if k.startswith(net+'/') and k.endswith('/'+pp.name)]
  if not matches:matches=[v for k,v in hashes.items() if k==net+'/'+pp.name]
  assert matches==[h],(path,matches);compared+=1
 assert compared==40;report['input_hash_replay']=compared
(p/'audit.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
