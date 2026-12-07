# IPD-185 — State and conditioning improve within-source prediction, but transfer is asymmetric

The frozen protocol used 120 original records (20 graphs, three settings, two repeats) and 1,365 supported star records across five resistances. Original labels were recomputed with the frozen two-lag conditional ranking; the star labels are the prior identical estimator scores. All seven state features use only the first 15,000 samples. For each fit, scaler and ridge parameters use training folds only. No clipping or held-out fitting.

Equal-fold mean absolute AUC prediction errors:

| Evaluation | Training mean | Core-only | Joint phase + conditioning | Joint wins vs mean |
|---|---:|---:|---:|---:|
| Original leave-one-graph-out | .0761 | .0737 | .0630 | 15/20 |
| Star hub1 leave-one-resistance-out | .1198 | .1029 | .1258 | 3/5 |
| Original → star hub1 | .2299 | .2296 | .1134 | 5/5 |
| Star hub1 → original | .1956 | .2036 | .3958 | 0/20 |

The combined model improves the within-original forecast, and improves over a weak constant baseline in one transfer direction. It generalizes poorly in the reverse direction and fails to beat the training mean across the star resistance holdouts. Other candidate hub assignments materially change the results: for star holdouts joint MAE .0919/.0875/.1013/.0971/.0737 for hubs 2–6, respectively; original-to-star joint fails against mean for all five alternative labels in all five folds. All alternatives are retained. This is another reason independent channel mapping matters. No assignment was selected by prediction performance.

The joint features are observational indicators, not a parameter-only physical prediction. In particular design conditioning derives from the first part of the very record whose ranking is evaluated. The analysis is retrospective, and original and star recordings differ in dimensionality, dynamical regime, topology and potentially acquisition. This result does not identify which of those causes the transfer loss or establish a new physical law. It quantifies limited predictability on unseen graphs within the original setup.

Next: test whether graph characteristics and nominal input settings alone predict D on held-out original configurations, and a distinct reduced dynamical model can forecast phase/conditioning before observing signals. No calibration of physical effective gain or independent channel wiring has been established.

Reproduce scripts/check_ipd185.py <outputs directory>, using pinned source ZIPs and original records. All 1,485 feature records, input hashes, 260 fold predictions (including all six hub assumptions) are retained in results/IPD-185-predictive-state.
