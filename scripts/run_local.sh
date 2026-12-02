#!/usr/bin/env bash
# Prepare the downloaded physical dataset on the Mac; never commit raw data.
set -euo pipefail
cd "$(dirname "$0")/.."
DOWNLOADS="${DOWNLOADS:-$HOME/Downloads}"
mkdir -p data/raw/R1 data/raw/structure
for name in R1.7z Structure.zip; do
  if [[ ! -f "data/raw/$name" ]]; then
    [[ -f "$DOWNLOADS/$name" ]] || { echo "Missing $DOWNLOADS/$name" >&2; exit 1; }
    ln -s "$DOWNLOADS/$name" "data/raw/$name"
  fi
done
if [[ ! -d .venv ]]; then
  "${PYTHON:-python3}" -m venv .venv
fi
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m src.inspect_data data/raw/R1.7z data/raw/Structure.zip
if command -v 7zz >/dev/null; then seven=7zz
elif command -v 7z >/dev/null; then seven=7z
else echo 'Install 7-Zip: brew install sevenzip' >&2; exit 1
fi
"$seven" x -y data/raw/R1.7z -odata/raw/R1
unzip -o data/raw/Structure.zip -d data/raw/structure
python -m src.inspect_data data/raw/R1
if [[ -f "$DOWNLOADS/in-search-of-interface-physics.html" ]]; then
  if [[ ! -f reader/index.html ]]; then
    cp "$DOWNLOADS/in-search-of-interface-physics.html" reader/index.html
    echo 'Reader imported locally; inspect before git add reader/index.html.'
  fi
fi
if [[ "${1:-}" != "--confirm-zero-index-0" ]]; then
  echo 'Preparation complete. Review archive indexing and source metadata before evaluation.'
  echo 'Run evaluation with:'
  echo 'source .venv/bin/activate'
  echo 'python -m src.evaluate --data data/raw/R1 --confirm-zero-index 0 --out results/IPD-01'
  exit 0
fi
python -m src.evaluate --data data/raw/R1 --confirm-zero-index 0 --out "results/IPD-01-$(date -u +%Y%m%dT%H%M%SZ)"
