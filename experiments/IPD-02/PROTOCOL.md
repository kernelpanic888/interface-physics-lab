# IPD-02 v0.1 — two-sided and cross-predictive detection
## Exploratory observation on R1
Retrospective score abs(log(max(R,1e-12))) on all 5959 residual windows in the IPD-01 archive gives AUC 0.7169750071818441 vs original 0.5242573972996265. No new calibrated FPR can be recovered from the provided test CSV alone. This is post hoc, not independent validation.

## Fixed next run
Use the existing inventory and loader; zero index 0 remains the documented operational assumption. R1 is exploratory; use another network (e.g. R2) without changing parameters to test generalization. Fit the existing nonlinear autonomous model on zero repeat 1. For repeat 2 zero and every repeat 3 condition, evaluate only the second half (samples 15000 onward, first 8 samples used as lag context). Score residual RMS and its absolute log; calibrate each independently at the 95th percentile of zero repeat 2. Compare persistence and correlation on identical windows.

Cross-prediction: within each recording fit standardized linear AR(2) independently per channel and a full VAR(2) with the same ridge 0.01 on its first 15000 samples. Predict on the second half without refitting. Compute log ratio of window mean squared standardized errors (restricted / full); positive gain indicates improved prediction using other channels, not a direct causal edge. Use strictly lagged predictors. Calibrate on zero repeat 2. Both halves are chronological, no shared targets. Since within-record adaptation uses observations from the coupled regime, this is detection, not prospective onset prediction.

Report AUC, calibrated FPR, sensitivity per strength, medians and descriptive Spearman. Fixed 500-sample disjoint windows; report dependency and one zero recording per network. No test tuning, no p-values from treating windows as independent. Target AUC >=0.8 and FPR <=0.1 on independent network; compare baselines even if they win. Report all outcomes. Physical topology recovery remains separate. Never overwrite IPD-01.

## Execution
python -m src.evaluate2 --data data/raw/R1 --network R1 --confirm-zero-index 0 --out results/IPD-02-R1

No empirical IPD-02 full run yet. Archive is on the operator's Mac.
