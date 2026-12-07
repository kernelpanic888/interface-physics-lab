# Interface Physics Lab

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24764727.svg)](https://doi.org/10.5281/zenodo.24764727)

Archived v0.13.0 (IPD-10): **[10.5281/zenodo.24787525](https://doi.org/10.5281/zenodo.24787525)**. Previous v0.12.0: **[10.5281/zenodo.24764728](https://doi.org/10.5281/zenodo.24764728)**. All versions: [10.5281/zenodo.24764727](https://doi.org/10.5281/zenodo.24764727).
TMI · Experimental Interface Physics Laboratory

**Public research repository. IPD-08 audited; IPD-09 completed with model-dependent results; IPD-10 diagnostic controls completed. See current state below.**

## Three-reader research programme · v0.16.0

- [Theory of Manifold Interfaces](https://chertogi-razuma-research.kernelpanic888.chatgpt.site/readers/theory-of-manifold-interfaces/#invariants): formal foundation.
- [Interface Physics Lab](https://chertogi-razuma-research.kernelpanic888.chatgpt.site/readers/interface-physics-lab/#ipd190-checkpoint): observability, IPD through 190.
- [The Interface Principle](https://chertogi-razuma-research.kernelpanic888.chatgpt.site/readers/interface-principle/): conditional prediction, FIP through 118.
- [Explicit bilingual research bridge and evidence boundaries](research/THREE-READER-BRIDGE.md).

Latest cumulative archive: [v0.16.0 DOI 10.5281/zenodo.24943791](https://doi.org/10.5281/zenodo.24943791); [concept DOI 10.5281/zenodo.24764727](https://doi.org/10.5281/zenodo.24764727).

## Research status · Paused pending new experimental data

We have reached the limits of the available experimental data. We significantly improved our ability to predict the response of a physical system. However, several competing models explain the observed effect almost equally well.

Further progress requires a new controlled experiment designed to distinguish those models. We are open to collaboration with experimental research groups and will resume the investigation when new data become available.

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

## Current public research state (2026-12-03)
This repository is public. IPD-08 archive audit and restored RESULT-R11-R12.md are available; canonical 4/4 and conditional-family16/16 pass, method-general20/24 fails. IPD-09 is preregistered at 6a8c006 before R13/R14 access. See experiments/IPD-09/RESULT.md and cumulative reader/index.html (RU/EN v0.13). reader/history preserves original v0.10 and explicitly reconstructed v0.11; original v0.11 was not recovered.

Original 1GB-per-network archives remain unchanged locally and publicly available from Zenodo 3521009, with independently checked MD5/SHA256 manifests in evidence/sources. They are not duplicated as oversized Git blobs. The received IPD-08 result ZIP and Structure.zip are committed unchanged. Source provenance, input hashes, environment and failed criteria are retained. Historical protocols and results remain in Git without rewritten commits. No universal or causal claim is made; channel↔node ordering remains assumed.

## Archival citation

The v0.12.0 GitHub release was automatically archived by the enabled Zenodo–GitHub integration. `.zenodo.json` supplies author/ORCID, secondary-dataset attribution, scientific limitations and archive metadata; `CITATION.cff` supports citation. Zenodo preservation is confirmed; release/zenodo-v0.12.0-verification.json records the download checksum and exact tagged-file comparison. `reader/published/` fixes the current public RU/EN reading, including the findings-first editorial view. Source dataset DOI3521009 identifies the original data, not this software release.


## IPD-10 diagnostic stage

[Protocol](experiments/IPD-10/PROTOCOL.md) · [Results and limits](experiments/IPD-10/RESULT.md) · [Verification](results/IPD-10-20261203/verification.json).96/96 independent ranks/D agree; valley survives24/24 network-setting cases at ridge.01; simple five-node model produces0/120 seed-setting valleys. Cause and channel mapping remain open. Raw model trajectories and negative outcomes retained. Existing v0.12.0 DOI predates this stage.


## v0.13.0 archive

[Version DOI10.5281/zenodo.24787525](https://doi.org/10.5281/zenodo.24787525) archives IPD-10 and all preceding evidence. Concept DOI10.5281/zenodo.24764727 remains unchanged. The v0.13.0 tag points to cf9bf9399a7beee33328e3461fa1f2d65c5c0c67 and is not moved by this post-publication citation update.

## v0.14.0

[Version DOI 10.5281/zenodo.24851738](https://doi.org/10.5281/zenodo.24851738).

[Cumulative release](https://github.com/kernelpanic888/interface-physics-lab/releases/tag/v0.14.0) · [Release notes](release/v0.14.0.md) · [RU reader](reader/index.html#ipd56-release) · [EN reader](reader/en.html#ipd56-release)
