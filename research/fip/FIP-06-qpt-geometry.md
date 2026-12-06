# FIP-06 — Is the measured geometry preserved by physical gates?

Status: negative result for a frozen exact/approximate geometric criterion conditional on nominal input/output calibration. Reanalysis of actual released experimental estimates, not raw counts or independent calibration. No claim about fundamental unitary evolution being violated.

## Source screening and provenance

- Zenodo 15925201 (photonic benchmarking): downloaded and MD5-verified all six files. The Python source contains cost and fidelity histories, not a complete preparation/output table; not adequate for unconstrained transfer geometry.
- Zenodo 15008144 (cold atom qudit): verified archive, 18 figure-related members; no explicitly identified full prep/measurement table in archive index.
- Zenodo 17541057, X. Zhang et al., experiment described in https://doi.org/10.1103/tjyk-sxn7, https://arxiv.org/abs/2511.04225 : verified archive 40,362,120 bytes, MD5 61dd2099e3ccef8ad13d90da938e2f60, SHA-256 cc0ac28f2802c2aae01dc1315648e18ee4251acdc3c6049f89a6fd9460ea7668, ZIP CRC all members passed. Contains raw_data/Fig2_QPT and extra_data/data_QPT/set1 CSVs, plus original analysis notebooks. Read selected notebook code as text, not executed. The file series are actual authors' experimental estimates; probabilities are not shot count integers.
- Zenodo 5146074, superconducting qubit gate-set tomography: verified archive and CRC, labeled data tables present; reserve for FIP-07. Metadata of other candidates retained.

Source archives and original metadata under sources/. No third-party code executed.
Protocol FIP-06-protocol.md fixed before examining selected values except one first record used to check header format. The first strict numeric-range assertion failed; corrected as documented in FIP-06-deviation.md to preserve all values and diagnostics, exactly as protocol intended. No threshold/selection changes.

## Method

Use the four named preparation pulses and three independent nominal tomography axes. For each gate fit an unconstrained real affine transfer y=A x+b to the four mean input/output Bloch vectors. This identifies a unique map conditional on nominal inputs and measurement basis; no positivity projection or unitary constraint. Use even/odd rows for train/test and swap as control. Report full-data diagnostics. Independently fit a proper rotation (SO(3)), scalar-scaled rotation (one gain), and nominal ideal rotation. Geometry of qubit transition probabilities here is related to Bloch inner products; it is not the canonical mechanical symplectic form of FIP-02.

Criterion frozen at ||AᵀA-I||F≤0.10, ||b||₂≤0.05, det A>0 in both splits. Synthetic ideal rotations, contractions and translations recover their known parameters (12 checks). 80 files, 20 complete groups, 960 rows. One explicitly unmatched test excluded by filename. No duplicate file content across groups. Complementary columns agree within ~5e-12.

## Results

| Subset | Groups | Both splits pass | Mean held-out affine RMSE | Rotation RMSE | Scale+rotation RMSE |
|---|---:|---:|---:|---:|---:|
| Fig2 | 4 | 0 | 0.04419 | 0.07620 | 0.07591 |
| set1 | 16 | 0 | 0.03722 | 0.10034 | 0.09814 |

Across all groups, affine beats rotation in 38/40 splits and both splits for 19/20 groups. Full-data criterion passes 1/20; split criteria individually pass 1/20 even and 2/20 odd. Four exactly determined preparation points cannot validate an affine law outside those input points. Held-out rows are repeats of the same preparation settings, not new states; row dependence is unknown and no inferential statistical significance asserted.

**Critical calibration failure:** 58/80 files contain reported values outside [0,1], 650 of 5760 numeric probability estimates (counting both complementary columns), min -0.162259, max 1.162259. 34/80 full-mean output vectors have norm >1; max 1.03386. Data were not clipped or projected. This is evidence of nonphysical *estimates*, not unphysical physical states. The measured deviations can arise from SPAM calibration, leakage, processing or actual gate noise. No independent SPAM calibration accompanies these chosen tables.

Post-hoc nominal sign control: 7/10 quarter-turn configurations are much closer to the opposite nominal rotation (negative instead of positive angle). This does not change affine/rotation geometry criterion, but confirms that gate names alone are not sufficient to identify nominal sign conventions across files. Do not interpret the ideal-gate RMSE as gate fidelity. All alternative outcomes retained in qpt_geometry_posthoc.json.

## Identifiability obstruction

If the underlying physical transfer on Bloch coordinates is R, observed linear part can be A=M R S, with unknown preparation linear transform S and measurement transform M. For one invertible A and arbitrary R in SO(3), choose M=A R^-1 and S=I. Thus uncalibrated linearly distorted observations cannot distinguish exact rotation from a nonisometric map. This is an algebraic countermodel (not a claim that arbitrary M is a valid quantum instrument); admissible SPAM models supply further constraints that need independent evidence.

Under common invertible M,S for two gates, A_i A_j^-1=M R_i R_j^-1 M^-1, so eigenvalues and determinant ratios of relative transfer maps can be compared without choosing a Euclidean gauge. This is a possible next test; common calibrations must be justified. More generally self-consistent gate sequence tomography has a similarity gauge freedom: geometry expressed in arbitrary reconstruction coordinates is not physical geometry unless independently calibrated.

## Next FIP-07

Use the verified 5146074 experimental sequences to reconstruct unconstrained gates by linear inversion of preparation/measurement tables, then test held-out sequence composition and similarity-invariant spectral certificates. Look for common positive quadratic form compatible with independently reconstructed gates without projecting them to rotations. Gauge-dependent Euclidean norms and eigenvector orientations must not be presented as calibrated physical quantities. Verify source schema and freeze test before numerical inspection. Neither these real QPT results nor the new test alone establish a universal TMI principle.

## Reproduce

Use Python 3.12, NumPy version in receipt. 
```sh
python qpt_geometry_audit.py > rerun.json
cmp rerun.json qpt_geometry_audit.json
python qpt_geometry_posthoc.py > rerun-posthoc.json
cmp rerun-posthoc.json qpt_geometry_posthoc.json
```
Both JSON receipts reproduced byte-identically. All raw archives retained.
