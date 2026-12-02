# IPD-08 — Interface Observability Spectroscopy
Status: fixed before scoring R11/R12. No empirical results.
Dataset: https://doi.org/10.5281/zenodo.3521009.
## Design
Two unused configurations, R11 and R12, every integer nominal coupling index 0–100. Fit repeat 1, evaluate repeat 3. No tuning. Reuse IPD-03 prediction_scores unchanged for the canonical conditional VAR lag 2/ridge 0.01, pairwise VAR and absolute Pearson correlation. Three one-factor conditional VAR sensitivity variants: lag 1/ridge 0.01, lag 4/ridge 0.01, lag 2/ridge 0.001. Identical preprocessing, held-out MSE criterion, symmetrization and EPS as IPD-03. No choice of best variant. Record local D (IPD-05 definition), AUC/AP, oracle precision@42, edge PLV, global phase coherence, per-pair scores and all local ranks.
## Primary criterion
For each network, require mean canonical conditional D at indices 3–7 > mean D at 15–25 AND mean D at 90–100 > mean D at 15–25. Strict inequalities, ties fail. Joint primary PASS requires all four contrasts. These bands are chosen before observing R11/R12, motivated by IPD-07. The two anchor contrasts at 5,20,100 are secondary. 
## Estimator sensitivity
Apply identical band contrasts separately to each of three sensitivity variants and both comparison methods. Report all four contrasts for every method, no rescue of primary failure. Conditional-family robustness requires every conditional variant to pass both networks; method-general robustness additionally requires pairwise and correlation to pass both. These are operational robustness checks, not proof of a physical mechanism. Report the lowest sampled D between indices 10 and 40, all tied locations (descriptive; not an inferred continuous extremum). Plot all 101 points without smoothing. No IID edge tests.
## Limits
Known graph used only for evaluation; D is not a standalone detector. Node-to-channel identity still assumed, not independently verified. Same apparatus, dependent edges, sparse replication (one held-out recording per condition), nominal index not absolute physical coefficient. Distinguish algorithm-dependent detectability from physical mechanism; even method-general success cannot establish a universal physical law or onset prediction.
## Reproducibility
Verify archive MD5 against Zenodo metadata, hash all recordings, record exact commit and environment, preserve logs and partial CSVs, no overwrites. Run bash scripts/run_ipd08.sh.
