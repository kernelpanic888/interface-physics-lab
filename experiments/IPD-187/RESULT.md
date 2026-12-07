# IPD-187 — Early signal state adds modest predictive value but misses R17

All 20 leave-graph-out folds and all 120 responses from IPD-185/186 were replayed with identical outcome and setting alignment. New fits used training-only standardization and alpha=1 ridge, with frozen feature families.

| Predictor | Equal-graph MAE | Correct strict-trough classification |
|---|---:|---:|
| Setting-specific mean | .05182 | 19/20 |
| Joint signal state only | .06295 | 18/20 |
| Setting + signal state | .04804 | 19/20 |
| Setting + signal state + topology | .04877 | 19/20 |
| Setting + signal state interactions | .04825 | 19/20 |

Early signals modestly improve average AUC forecast over the simple nominal-setting baseline in the original apparatus (.00378 absolute AUC, roughly 7.3% relative MAE). Additional topology and interaction features do not improve on the additive state model. All setting-conditioned models still predict a trough on the R17 exception. Its actual repeat-averaged D at 5/20/95 is .70748/.68523/.57830, versus additive state predictions .74916/.64130/.74862. Thus the key unusual feature is the weak strong-setting recovery, and the model fails to anticipate it. These observations are retrospective and one graph is insufficient for an independent mechanistic conclusion.

Next: examine R17 and its independently recorded repetitions and neighboring settings under the same frozen scoring rule, comparing high-gain state metrics and numerical conditioning with the rest of the original ensemble. Keep that diagnostic separate from the prior held-out prediction. A physically calibrated model predicting an entirely new apparatus remains unavailable.

Reproduce with scripts/check_ipd187.py using IPD-185/186 receipts. All per-graph scores, profiles and 120-record predictions retained in results/IPD-187-setting-state/forecasts.json.
