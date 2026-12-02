# IPD-04 v0.1 — Interface distinguishability window
Status: fixed before R3/R4 scoring; no empirical results.
Dataset: https://doi.org/10.5281/zenodo.3521009
R1/R2 motivated the hypothesis. R3/R4 are new configurations of the same apparatus.
## Primary hypothesis
In each of R3 and R4, mean conditional-edge AP at indices 5 and 10 exceeds both AP at zero index and mean AP at indices 50 and 100. Mean phase coherence at 50 and 100 must also exceed mean phase coherence at 5 and 10. Strict inequalities; report each component and joint pass. Both networks must pass for overall success. Index 20 is descriptive. No tuning or selection of another window. Relative accuracy hypothesis, not a claim of useful absolute accuracy.
## Method
Reuse IPD-03 prediction_scores and ranking_metrics unchanged. Indices 0,5,10,20,50,100; fit repeat 1 and evaluate repeat 3. Index 0 is the operational minimum-coupling control. Preserve all three methods, all edge scores, ROC AUC, AP and oracle precision@42. Same explicit identity mapping assumption, unverified; never optimize channel labels using scores.
Phase coherence proxy: demean each test voltage channel, calculate Hilbert analytic phase, discard 500 samples at either end, then average the instantaneous magnitude of the mean unit phase vector. Also report mean absolute pairwise Pearson correlation. Scalar voltage phase is a proxy, not complete state synchronization. Report descriptive Spearman association between phase coherence and conditional AP across nonzero indices; no causal or statistical significance claim.
## Provenance
Verify original archive MD5 against Zenodo; hash source recordings and truth file SHA-256; record Git commit, package versions, criteria, complete metrics and graphics. Preserve all failures. Do not overwrite results. Data source archive names R3.7z, R4.7z, Structure.zip. No empirical result until execution.
