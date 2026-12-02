#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
network="${1:-R1}"
out="results/IPD-02-$network-$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$out"
source .venv/bin/activate
python -m unittest discover -s tests -v
python -u -m src.evaluate2 --network "$network" --data "data/raw/$network" --confirm-zero-index 0 --out "$out" 2>&1 | tee "$out.log"
cp "$out.log" "$out/run.log"
zip -r "$HOME/Downloads/$(basename "$out").zip" "$out"
echo "Result archive: $HOME/Downloads/$(basename "$out").zip"
