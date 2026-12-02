#!/usr/bin/env bash
# macOS: run from any directory. Never overwrite an earlier run.
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="$PWD"
DOWNLOADS="${DOWNLOADS:-$HOME/Downloads}"
mkdir -p "$DOWNLOADS" results
stamp="$(date -u +%Y%m%dT%H%M%SZ)-$$"
out="$ROOT/results/IPD-06-$stamp"
raw="$ROOT/data/raw/ipd06/$stamp"
bundle="$DOWNLOADS/IPD-06-$stamp.zip"
mkdir "$out"
mkdir -p "$raw"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
run_all() (
  set -euo pipefail
  echo "IPD-06 | $(date -u) | $(git rev-parse HEAD)"
  if [[ -n "$(git status --porcelain --untracked-files=no -- src tests scripts experiments/IPD-06 requirements.txt)" ]]; then
    echo "Tracked experiment code is modified; refusing unrecorded run." >&2; exit 1
  fi
  compatible() { "$1" -c 'import sys; sys.exit(not ((3,10) <= sys.version_info[:2] <= (3,13)))' >/dev/null 2>&1; }
  envdir="$ROOT/.venv"
  if [[ -e "$envdir" ]] && ! compatible "$envdir/bin/python"; then
    envdir="$ROOT/.venv-ipd06"
  fi
  if ! compatible "$envdir/bin/python"; then
    if [[ -e "$envdir" ]]; then echo "Incompatible $envdir; preserving it." >&2; exit 1; fi
    py=""
    for candidate in "${PYTHON:-}" python3.11 python3.12 python3.13 python3.10 python3; do
      if [[ -n "$candidate" ]] && command -v "$candidate" >/dev/null 2>&1 && compatible "$candidate"; then py="$candidate"; break; fi
    done
    if [[ -z "$py" ]]; then
      command -v brew >/dev/null || { echo "Install Python 3.11 or Homebrew." >&2; exit 1; }
      brew install python@3.11
      py="$(brew --prefix python@3.11)/bin/python3.11"
    fi
    "$py" -m venv "$envdir"
  fi
  python="$envdir/bin/python"
  "$python" --version
  "$python" -m pip install -r requirements.txt
  "$python" -m pip freeze > "$out/environment.txt"
  "$python" -m unittest discover -s tests -v
  if command -v 7zz >/dev/null; then seven=7zz
  elif command -v 7z >/dev/null; then seven=7z
  else
    command -v brew >/dev/null || { echo "Install 7-Zip." >&2; exit 1; }
    brew install sevenzip
    seven="$(brew --prefix sevenzip)/bin/7zz"
  fi
  # Resolve known archive checksums from live Zenodo metadata, with no silent fallback.
  curl --fail --location --retry 3 "https://zenodo.org/api/records/3521009" -o "$out/zenodo.json"
  "$python" - "$out/zenodo.json" <<'PY'
import json,sys
m=json.load(open(sys.argv[1]))
assert str(m["id"])=="3521009"
names={f["key"]:f["checksum"] for f in m["files"]}
for name in ["Structure.zip"]+[f"R{i}.7z" for i in range(1,7)]:
    assert names[name].startswith("md5:"),name
PY
  for name in Structure.zip R1.7z R2.7z R3.7z R4.7z R5.7z R6.7z; do
    if [[ -f "$DOWNLOADS/$name" ]]; then archive="$DOWNLOADS/$name"
    elif [[ -f "$ROOT/data/raw/$name" ]]; then archive="$ROOT/data/raw/$name"
    else
      archive="$DOWNLOADS/$name"
      curl --fail --location --retry 3 --continue-at - --output "$archive.part" "https://zenodo.org/records/3521009/files/$name?download=1"
      mv "$archive.part" "$archive"
    fi
    ln -s "$archive" "$raw/$name"
  done
  "$python" - "$raw" "$out" <<'PY'
import json,sys
from pathlib import Path
from src.inspect_data import digest
raw,out=map(Path,sys.argv[1:])
expected={f["key"]:f["checksum"].split(":",1)[1] for f in json.loads((out/"zenodo.json").read_text())["files"]}
records={}
for name in ["Structure.zip"]+[f"R{i}.7z" for i in range(1,7)]:
    p=raw/name
    md5=digest(p,"md5")
    if md5!=expected[name]:
        raise SystemExit(f"MD5 mismatch: {p}; original preserved")
    records[name]={"md5":md5,"sha256":digest(p),"bytes":p.stat().st_size}
(out/"archives.json").write_text(json.dumps(records,indent=2)+"\n")
PY
  mkdir "$raw/structure"
  unzip -q "$raw/Structure.zip" -d "$raw/structure"
  for network in R1 R2 R3 R4 R5 R6; do
    mkdir "$raw/$network"
    patterns=()
    for i in 0 5 10 20 50 100; do
      for rep in 1 3; do patterns+=("-ir!ST_${i}_${rep}.dat"); done
    done
    # Fresh extraction from verified archive avoids stale or modified cached records.
    "$seven" x -y "$raw/$network.7z" "-o$raw/$network" "${patterns[@]}"
  done
  "$python" -u -m src.geometric_conditions --data "$raw" --structure "$raw/structure" --out "$out/analysis"

)
# Parent always collects stdout/stderr and packages whatever was produced.
set +e
run_all 2>&1 | tee "$out/run.log"
codes=("${PIPESTATUS[@]}")
set -e
printf 'experiment_exit=%s\ntee_exit=%s\n' "${codes[0]}" "${codes[1]}" > "$out/exit-status.txt"
(cd "$ROOT/results" && zip -qr "$bundle" "$(basename "$out")")
echo "Attach this archive: $bundle"
if [[ "${codes[0]}" != 0 ]]; then exit "${codes[0]}"; fi
exit "${codes[1]}"
