# Interface Physics Lab
TMI · Experimental Interface Physics Laboratory

**Private research workspace. Status: initial implementation; no empirical results yet.**

## IPD-01 — Interface Detection Benchmark
Can deviations from autonomous dynamics detect experimentally controlled coupling?

Dataset: Vera-Ávila et al., [Zenodo 3521009](https://doi.org/10.5281/zenodo.3521009), [Data in Brief article](https://doi.org/10.1016/j.dib.2019.105012).

- A: detect coupling from held-out recordings.
- B: explore the relationship of detection score to coupling strength (not yet a calibrated estimator).
- C: recover physical topology (planned).

## Local setup (Python 3.11)
```sh
git clone https://github.com/kernelpanic888/interface-physics-lab.git
cd interface-physics-lab
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m unittest discover -s tests -v
mkdir -p data/raw/R1 data/raw/structure
```

Place the original archives in data/raw. Verify checksums:
```sh
python -m src.inspect_data data/raw/R1.7z data/raw/Structure.zip
```
Extract R1.7z using 7z/7zz and Structure.zip using unzip:
```sh
7z x data/raw/R1.7z -odata/raw/R1
unzip data/raw/Structure.zip -d data/raw/structure
python -m src.inspect_data data/raw/R1
```

Inspect source metadata before running. The methods section identifies ST_0_Y.dat as zero coupling; the Fig. 3 caption names ST_1_1 as zero. Confirm archive indexing against metadata; do not silently relabel. Once confirmed:
```sh
python -m src.evaluate --data data/raw/R1 --confirm-zero-index 0 --out results/IPD-01
```

The loader expects 30,000 rows, 28 columns and ST_X_Y.dat names. Actual archive bytes have not yet been inspected, so delimiter/format adaptation may be required. Use --delimiter ',' if inspection confirms CSV.

See [protocol](experiments/IPD-01/PROTOCOL.md). Raw data, generated arrays and local environments are excluded from Git. No public release or Pages deployment.
