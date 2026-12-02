# IPD-03 v0.1 — structural topology reconstruction
Status: frozen initial protocol, no empirical results.
Dataset: https://doi.org/10.5281/zenodo.3521009 ; https://doi.org/10.1016/j.dib.2019.105012.
## Hypothesis
Conditional lagged predictive gains can rank physical edges above nonedges and improve average precision over absolute correlation and pairwise gains. Predictive associations are not necessarily direct causal effects.
## Fixed design
R1 and R2, nominal coupling indices 0, 5, 10, 20, 50, 100, repeats 1 (fit) and 3 (evaluate). Index 0 is an operational zero assumption. No tuning using adjacency or test scores. Models use training means/stds, lag 2, ridge 0.01, unpenalized intercept. Train and test recordings are separate. At each index, compare absolute Pearson correlation on test, pairwise lagged gain (own history versus own and source history), and conditional gain (all lagged channels versus all except source). Symmetrize predictive gains by arithmetic mean of directions. All scores high = edge. Rank all 378 unordered pairs; diagonal excluded.
## Ground truth
Net_R.dat must be a binary symmetric 28x28 matrix with zero diagonal and both classes present. Verify channel order from source documentation or accompanying metadata before passing --confirm-channel-order. Identity mapping is an explicit assumption if no independent mapping is available; document basis in --mapping-note. Do not optimize the permutation on observed scores. Abort on incompatible matrix format.
## Endpoints
ROC AUC, average precision (AP), edge prevalence as random AP reference, precision at true edge count (oracle edge-count diagnostic, not deployable threshold). Record all indices and both networks. Zero coupling is a negative-control regime: physical wiring labels need not be inferable when coupling is disabled. Preselect index 20 as primary; others are descriptive sensitivity analysis, not a way to cherry-pick success.
Candidate success: conditional AUC >= 0.80 and conditional AP exceeds both baselines at index 20 in both R1 and R2. If not, report failure. R1/R2 already seen for aggregate detection but not topology labels in this analysis; further networks needed for independent validation. No p-values from treating dependent edges as independent. Do not claim real-time detection, causal identification, or physical theory proof.
## Reproducibility
Store every edge score, metrics, truth matrix plots, source hashes and Git commit, mapping note. Do not overwrite previous experiments.
