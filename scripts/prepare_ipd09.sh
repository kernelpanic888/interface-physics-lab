#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/raw/ipd09
for n in "$@"; do
  case "$n" in R11|R12|R13|R14) ;; *) exit 2 ;; esac
  target="data/raw/$n.7z"
  if [[ -f "/Users/panic/Downloads/$n.7z" ]]; then target="/Users/panic/Downloads/$n.7z";
  elif [[ ! -f "$target" ]]; then
    curl -fL --retry 2 -C - "https://zenodo.org/records/3521009/files/$n.7z?download=1" -o "$target.part"
    mv "$target.part" "$target"
  fi
  .venv/bin/python - "$target" "$n" <<'PY'
import sys,json,hashlib
from pathlib import Path
p=Path(sys.argv[1]); n=sys.argv[2];fs=json.load(open('evidence/sources/zenodo-3521009.json'))['files'];expected=next(f['checksum'] for f in fs if f['key']==n+'.7z')
h=hashlib.md5();s=hashlib.sha256()
with p.open('rb') as f:
 for b in iter(lambda:f.read(1024*1024),b''):h.update(b);s.update(b)
assert 'md5:'+h.hexdigest()==expected
out=Path('evidence/sources')/(n+'-archive.json')
record=dict(source='https://zenodo.org/records/3521009/files/'+n+'.7z',md5=h.hexdigest(),sha256=s.hexdigest(),bytes=p.stat().st_size,local=str(p.resolve()))
if out.exists(): assert json.loads(out.read_text())==record
else:out.write_text(json.dumps(record,indent=2)+'\n')
PY
  if [[ ! -d "data/raw/ipd09/$n" ]]; then
    mkdir "data/raw/ipd09/$n"
    patterns=()
    for i in 0 3 5 7 15 20 25 90 95 100; do for rep in 1 3; do patterns+=("-ir!ST_${i}_${rep}.dat");done;done
    7zz x -y "$target" "-odata/raw/ipd09/$n" "${patterns[@]}"
  fi
done
