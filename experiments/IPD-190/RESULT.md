# IPD-190 — Spatial predictor improvement on R17 does not generalize across graphs

All 120 archive records and adjacency hashes matched IPD-185; first-half gate fractions replayed within 1e-12. The fixed spatial features were calculated for actual assumed labels and eight degree-stratified controls. Twenty leave-graph-out folds were scored with 19 candidate predictors.

| Predictor | Equal-graph MAE all | Strong 95 MAE |
|---|---:|---:|
| Setting mean | .05182 | .06137 |
| Setting + state | .04804 | .05410 |
| Setting + state + spatial | .04961 | .05537 |
| Centered state residual | .04837 | .05290 |
| Centered state + spatial residual | .05010 | .05506 |

Actual spatial descriptors worsen mean error versus nonspatial state both in the direct fit and residual fit. The eight degree-stratified controls have direct-fit errors ranging .04697–.05016, with seven below the observed-label spatial error. Residual control errors range .04769–.05085, with seven below observed-label residual spatial error. Thus the tested spatial features do not improve outer-graph prediction or demonstrate edge-placement specificity. All setting-based variants classify 19/20 dip profiles and miss R17. This is a negative transfer result; it does not contradict the separate R17 repeat-level result in IPD-189, where the graph remains fixed across repetitions.

The available evidence supports a local role of spatial organization in predicting changes within one network, but no reliable general predictor of the observed trough from graph structure and signal state alone. The assumed channel mapping, unknown physical effective gains, estimator dependence and missing controlled hardware interventions limit causal conclusions.

Reproduce with scripts/check_ipd190.py; all spatial controls, features and forecasts retained in results/IPD-190-spatial-graphs. Next update the public reader with IPD-167–190 including independent negative transfer and this no-generalization result. The physical IPD-170 intervention remains the direct way to discriminate proposed mechanisms.
