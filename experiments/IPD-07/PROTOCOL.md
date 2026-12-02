# IPD-07 — Interface Observability Regimes
Status: fixed before scoring R7–R10. No empirical results.
Dataset: https://doi.org/10.5281/zenodo.3521009.
## Primary hypothesis
IPD-06 showed retrospectively that conditional local D at index 20 was below both indices 5 and 100 on R1–R6. Test the same strict contrasts on each of four previously unused networks R7, R8, R9, R10:
- D(5) > D(20)
- D(100) > D(20)
Joint primary PASS requires both inequalities on ALL four networks (8/8). Report each network and each signed difference, regardless of outcome. Ties fail. No minimum absolute D is implied.
## Fixed method
Reuse IPD-03 prediction_scores and IPD-05 local_candidates/local_rank unchanged. Train on repeat 1 and evaluate repeat 3 (primary). Train on repeat 1 and evaluate repeat 2 (sensitivity, not independent of primary because training is shared). No tuning or changes after viewing results. Evaluate all six previous indices 0,5,10,20,50,100; only 5,20,100 enter the primary decision. Report sensitivity decision separately; it cannot rescue a primary failure. Record all three score methods, all pair scores, local edge diagnostics, AUC/AP, phase coherence and PLV. Local D compares a true edge with distance-two nonedges sharing an endpoint; averaged equally over eligible edges. Same eligible set at all levels and repeats. Use graph labels for evaluation only, not prediction. No inferential p-values for dependent edges. Index/100 is normalized nominal coupling, not a measured physical coefficient. Node-to-channel identity is assumed, not independently established. Same apparatus, four new configurations; no universal law, causal mechanism, continuous extrema or onset prediction established.
## Reproducibility
Use the existing macOS pipeline; verify archive MD5 against Zenodo metadata, hash every input, record package versions, commit, full scores, tests and log. Keep all earlier runs. No overwrites. Run: bash scripts/run_ipd07.sh
