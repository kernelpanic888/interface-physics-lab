#!/usr/bin/env bash
# macOS: run from any directory. Never overwrite an earlier run.
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="$PWD"
DOWNLOADS="${DOWNLOADS:-$HOME/Downloads}"
mkdir -p "$DOWNLOADS" results
stamp="$(date -u +%Y%m%dT%H%M%SZ)-$$"
out="$ROOT/results/IPD-05-$stamp"
raw="$ROOT/data/raw/ipd05/$stamp"
bundle="$DOWNLOADS/IPD-05-$stamp.zip"
mkdir "$out"
mkdir -p "$raw"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
run_all() (
  set -euo pipefail
  echo "IPD-05 | $(date -u) | $(git rev-parse HEAD)"
  if [[ -n "$(git status --porcelain --untracked-files=no -- src tests scripts experiments/IPD-05 requirements.txt)" ]]; then
    echo "Tracked experiment code is modified; refusing unrecorded run." >&2; exit 1
  fi
  compatible() { "$1" -c 'import sys; sys.exit(not ((3,10) <= sys.version_info[:2] <= (3,13)))' >/dev/null 2>&1; }
  envdir="$ROOT/.venv"
  if [[ -e "$envdir" ]] && ! compatible "$envdir/bin/python"; then
    envdir="$ROOT/.venv-ipd05"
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
  # Find original archives, download only when missing. A bad hash is never silently replaced.
  for name in R5.7z R6.7z Structure.zip; do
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
import hashlib,json,sys
from pathlib import Path
root,out=map(Path,sys.argv[1:])
expected={"R5.7z":"416055527168fc703f73b1768a28b03e","R6.7z":"da04f1f164fb29301285ac0cbef92c36","Structure.zip":"6f20340e9a3ba2072dbe2d36af1d6e40"}
from src.inspect_data import digest
records={}
for name,md5 in expected.items():
    p=root/name
    observed=digest(p,"md5")
    print(name,observed,flush=True)
    if observed!=md5:
        raise SystemExit(f"MD5 mismatch: {p}; original preserved")
    records[name]={"md5":observed,"sha256":digest(p),"bytes":p.stat().st_size}
(out/"archives.json").write_text(json.dumps({"source":"https://zenodo.org/records/3521009","files":records},indent=2)+"\n")
PY
  mkdir "$raw/structure"
  unzip -q "$raw/Structure.zip" -d "$raw/structure"
  for network in R5 R6; do
    mkdir "$raw/$network"
    patterns=()
    for i in 0 5 10 20 50 100; do
      for rep in 1 3; do patterns+=("-ir!ST_${i}_${rep}.dat"); done
    done
    "$seven" x -y "$raw/$network.7z" "-o$raw/$network" "${patterns[@]}"
    "$python" - "$raw/$network" <<'PY'
from pathlib import Path
import sys
from src.topology import INDICES,unique
root=Path(sys.argv[1])
for i in INDICES:
    for rep in (1,3):
        unique(root,f"ST_{i}_{rep}.dat")
print("12 required recordings located")
PY
    "$python" -u -m src.local_geometry --network "$network" --data "$raw/$network" --structure "$raw/structure" \
      --mapping-note "Assumed identity mapping between measured columns and physical node labels; not independently verified" \
      --out "$out/$network"
  done
  "$python" - "$out" <<'PY'
import json,sys
from pathlib import Path
out=Path(sys.argv[1])
runs={n:json.loads((out/n/"run.json").read_text())["decision"] for n in ("R5","R6")}
summary={"networks":runs,"joint_pass":all(r["passed"] for r in runs.values())}
(out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary,indent=2))
PY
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
