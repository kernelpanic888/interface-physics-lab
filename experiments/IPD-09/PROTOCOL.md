# IPD-09 — Predictor conditioning and estimator dependence
Frozen 2026-12-03 before downloading, extracting or scoring any R13+ recording.

## Scope and separation
Stage A: mechanistic numerical audit on already observed R11/R12, indices 0,3,5,7,15,20,25,90,95,100, repeats 1→3. This is exploratory relative to IPD-08; no new confirmatory replication claim.
Stage B: locked replication on unused R13/R14, same grid and repeats, once Stage A code passes tests. No tuning after scoring R13/R14. No R15+ access in this protocol.

## Fixed estimators
Conditional VAR lag 2 with ridge 0, 1e-6, 1e-4, .001, .01, .1, 1. Zero-ridge uses explicit SVD least squares (rcond=1e-12); others use the existing sufficient-statistic estimator. Record all results, including exceptions/nonfinite diagnostics; never select the best ridge.
Record eigenvalue minimum/maximum, condition number of standardized centered training Gram matrix and each regularized matrix, effective rank (relative threshold 1e-12), held-out full-model MSE, coefficient norm and effective degrees of freedom.
Independent mathematical controls: absolute Spearman correlation, absolute Ledoit-Wolf precision partial correlation, existing Pearson and pairwise VAR, and phase locking value. These are method controls, not independent researchers or apparatus.

## Decisions and controls
For every network and estimator report local D at every fixed index, average across weak {3,5,7}, middle {15,20,25}, strong {90,95,100}, and both strict differences weak−middle and strong−middle. This sparse-grid design differs from IPD-08 dense bands. Primary replication is canonical .01 passing all four contrasts on R13/R14. Robustness requires every ridge/control passing all four; failure retained and cannot rescue primary failure. No significance tests treating edges as IID.
Record correlation (Spearman, descriptive only) between log10(condition) and D for each ridge, without causal attribution. Validate direct residual MSE versus Gram formula and independently implemented SVD augmented ridge predictions on deterministic synthetic data and one real case. Fixed-seed 20261203 random channel-label permutations (100) provide descriptive mapping sensitivity for canonical D at index20; not verification of channel identity and not an IID p-value.

## Provenance and boundaries
Verify Zenodo MD5 and SHA256 original archives, preserve archives, hash every input used, save exact commit/environment/stdout/stderr, use non-overwriting output directory. Review Zenodo 3521009 description, original article and Structure.zip for explicit channel↔node ordering. Distinguish source convention from independently verified wiring; never infer mapping by optimizing graph fit. Report ambiguities unresolved.
No physical causality, universal law, independently replicated apparatus, complete synchronization threshold, or physical coupling calibration is established. If blocked preserve failure logs and state what was and was not executed.
