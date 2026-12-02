#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
network="${1:-R1}"
case "$network" in R1|R2) ;; *) echo "Use R1 or R2" >&2; exit 1;; esac
source .venv/bin/activate
if [[ "${2:-}" != "--confirm-channel-order" || -z "${3:-}" ]]; then
  echo "Inspect physical adjacency and confirm channel order, or document identity assumption explicitly."
  find data/raw/structure -name "Net_${network#R}.dat" -exec head -n 3 {} \;
  echo 'Usage: bash scripts/run_ipd03.sh R1 --confirm-channel-order "mapping evidence or explicit assumption"'
  exit 1
fi
python -m unittest discover -s tests -v
out="results/IPD-03-$network-$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$out"
python -u -m src.topology --network "$network" --data "data/raw/$network" --structure data/raw/structure --confirm-channel-order --mapping-note "$3" --out "$out" 2>&1 | tee "$out.log"
cp "$out.log" "$out/run.log"
zip -r "$HOME/Downloads/$(basename "$out").zip" "$out"
echo "Result archive: $HOME/Downloads/$(basename "$out").zip"
