# FIP-07 — Extracting structure without choosing a calibrated coordinate gauge

Status: independent reconstruction from experimental outcome counts, negative/conditional geometry result, not a new physical law.

## Source

K. Rudinger et al., Characterizing mid-circuit measurements on a superconducting qubit using gate set tomography, https://arxiv.org/abs/2103.03008 ; actual data archive Zenodo https://doi.org/10.5281/zenodo.5146074 (v1.0.2).
Original ZIP (SHA256 e3735bfc0d279f4bb9c477297610e686f098f64dc20c6c80b6c0b86d3414e794), metadata, CRC verified; authors' README and notebook design read as text. Only no_Iz member used, excluding mid-circuit measurement. 39 delays, 92 sequences, 3,674,112 recorded binary outcomes. All sequence labels parsed, parentheses removed and counts checked for nonnegative integers and positive totals. No third-party code executed.
Protocol frozen in FIP-07-protocol.md before count inspection.

## Mathematical construction

Let p(w) be measured probability for a sequence of device operations w. With 4 preparation and measurement fiducials (empty, Gx, Gy, GxGx), form B_{ij}=p(prep_j then meas_i), B_g_{ij}=p(prep_j then g then meas_i). A linear realization of dimension four, if B invertible, gives observable-coordinate map F_g=B_g B^-1. Initial vector is B[:,empty]; readout is first coordinate. This reconstructs all maps unconstrained. It is a linear realization conditional on the assumed dimension and time-homogeneous composition. Similarity changes leave eigenvalues, determinant and sequence probabilities fixed, but not arbitrary Euclidean matrix norms.

Use 40 unique training sequences to identify B and B_g; predict remaining 52 at each delay by ordered multiplication. Secondary overcomplete six-fiducial rank-4 SVD uses all corresponding sequences, not a held-out check. Both exact synthetic conjugated rotation and contraction controls recover known predicted probabilities and determinant; no geometry constraint imposed.

## Experimental results

Primary B condition range 5.92–8.24. Mean held-out probability RMSE over 39 delays 0.06392 vs constant train mean 0.27179; improvement at all 39 delays. But 178/2028 predictions outside [0,1]. They are retained without clipping; the unconstrained model is not a valid physical channel fit in general.

If F preserves a positive definite quadratic form H, H^(1/2) F H^(-1/2) is orthogonal; therefore all eigenvalue moduli must be 1. This is necessary, not sufficient absent diagonalizability and common H. Frozen descriptive tolerance max_i ||lambda_i|-1|≤0.02.

| gate | passing delays primary | passing delays secondary | median defect primary | median defect secondary |
|---|---:|---:|---:|---:|
| Gi | 3/39 | 20/39 | 0.06580 | 0.01784 |
| Gx | 8/39 | 38/39 | 0.04119 | 0.00465 |
| Gy | 10/39 | 37/39 | 0.03210 | 0.00771 |
| all three | 1/39 | 19/39 | — | — |

The strong estimator sensitivity prevents interpreting this as a precise physical deviation from rotation symmetry. Smallest singular-vector candidate of the simultaneous linear equations F_gᵀHF_g=H is positive definite only 10/39 in primary coordinates; no exact/approximate SPD feasibility claim from that single vector, and the singular value metric is gauge dependent. Full matrices, singular values, eigenvalues, sequences, predicted/observed probabilities and holdout counts retained.

## Conditional sampling sensitivity

Supplemental gst_sampling_audit.py resamples the training count rows as independent binomials conditional on the observed rates (512 repetitions per delay = 19,968 reconstructions; seed fixed), without clipping predictions. The 2.5% percentile of spectral defect exceeds 0.02 in 25/39 Gi, 7/39 Gx, 9/39 Gy cases. Approximate predictive bands from training resampling plus a separate per-observation Hoeffding margin for held-out counts contain 1999/2028 observed rates. This is a conditional sensitivity exercise, not a joint confidence procedure, not proof of systematic physical nonunitarity; unknown time correlations, state-preparation error and model inadequacy remain. 114,689 of 1,038,336 resampled predictions fall outside [0,1]. The unconstrained estimates can be noisy despite predictive utility.

## Broader consequence for TMI

We now have an operationally defined vector representation of differences between experimental preparation sequences, not merely a chosen geometry. It predicts many unseen sequence combinations without forcing unitary evolution, but does not establish a unique conserved quadratic form. The spectrum is gauge invariant *within the reconstructed model*, not a model-free law of nature. No-geometry baseline loses, exact isometric dynamics is not robustly validated, and data do not fix a physical Euclidean calibration.

Next FIP-08: pursue a more intrinsic interface directly from the set of **possible future observations**, with distinguishability defined by maximum readout-probability difference over that set. Test the theorem that allowed transformations contract this distance when future tests are closed under composition; invertible transformations with allowed inverses preserve it exactly, with no metric-preservation axiom. Need distinguish operational equivalence, norm-preserving gate group, and physical charges. Use exact finite controls and the same count data as a finite-test illustration (finite horizon does not imply closure); investigate measurable reversibility rather than imposing symmetry. Then connect to conservation via independently identifiable generator, if possible. Global physical objective remains open.

## Reproduction

Use bundled Python 3.12, numpy 2.3.5.
```sh
python gst_structure_audit.py > rerun.json
cmp rerun.json gst_structure_audit.json
python gst_sampling_audit.py > sampling-rerun.json
cmp sampling-rerun.json gst_sampling_audit.json
```
Both receipts byte-identical on two runs.
