# IPD-189 — Spatial phase organization helps explain strong-regime repeat variation in R17

All 303 pinned R17 records were replayed and their first-half spatial features extracted. Top seven Laplacian modes, edge/nonedge phase margin and gated cut fraction were computed on the same assumed graph mapping. Each of the three complete archived repetitions was held out in turn; models fit only the remaining two repeats. Models were frozen after earlier D outcomes were known, making this a retrospective repeat-level comparison.

| Predictor | Equal-repeat MAE (all settings) | MAE strong 90..100 |
|---|---:|---:|
| Other repeats' setting mean | .06131 | .11819 |
| Nominal trend + phase/conditioning | .05733 | .09995 |
| Nominal trend + phase/conditioning + spatial | .05551 | .09620 |
| Setting mean + nonspatial residual | .06328 | .10113 |
| Setting mean + spatial residual | .06162 | .07984 |

The spatial residual model improves strong-range forecasts in all three held repetitions (MAE .05602/.10698/.07651 versus .08944/.14594/.11920 for the setting mean). Its full-range MAE is marginally worse than setting mean. The nonresidual spatial model improves full-range MAE in all three repeats, but the difference from nonspatial model is modest. This result indicates that which nodes participate in subharmonic organization, relative to the assumed graph, carries predictive information beyond overall phase order in this R17 archive. It does not uniquely identify the physical cause. All features require observed voltages; this is not a parameter-only prediction. The three repeats share one graph and one apparatus.

Next test the spatial residual predictor with outer graph holdout using original anchor records, avoiding tuning to R17; use a graph-independent control such as degree-preserving label shuffles to verify the contribution comes from actual assumed edge placement rather than merely group prevalence. No independent hardware intervention has yet been acquired.

Reproduce with scripts/check_ipd189.py; all first-half features, archive member hashes, per-repeat predictions and MAEs retained in results/IPD-189-spatial-repeat.
