# IPD-186 — Nominal input setting predicts the original dip better than the feature models

The fixed 120 D records from IPD-185 were predicted with one complete graph excluded in each fold. No waveform information entered predictors. Topology features and three nominal setting indicators were frozen before fitting. The initial attempt stopped on a duplicate output dictionary key; renamed the forecast field setting_mean without altering fit or selection logic and reran.

| Predictor | Equal-graph MAE | Correct strict-trough classification |
|---|---:|---:|
| Global training mean | .07609 | 1/20 |
| Setting-specific training mean | .05182 | 19/20 |
| Setting + topology, ridge | .05329 | 19/20 |
| Setting × topology, ridge | .05472 | 19/20 |

The actual repeat-average AUC has a strict middle dip on 19/20 graphs. All three setting-based models predict a dip for every held-out graph; none identifies the exception. The setting-specific mean is more accurate than the topology models and the earlier phase-only or joint phase/conditioning models (IPD-185 joint MAE .0630) on the same records. Thus a prediction of the original apparatus's sampled D dip can be made using only nominal setting and earlier graphs, but the tested graph metrics add no accuracy. This is retrospective internal generalization within one apparatus and three preselected settings. It does not locate the dip for a new physical system, independently calibrate effective coupling, or establish a causal mechanism.

Next test whether signal descriptors add value beyond the setting-specific baseline, using matched leave-graph-out folds and no tuning against the known test outcomes. The ultimate physical test requires an independently measured coupling configuration and component parameters before prediction; the star transfer in IPD-184 is negative/conditional and cannot serve as confirmation of a universal law.

Reproduce with PYTHONPATH=. .venv/bin/python scripts/check_ipd186.py in clean output directory. All graph features, hashes, fold scores and 120 per-record predictions retained in results/IPD-186-parameter-forecast.
