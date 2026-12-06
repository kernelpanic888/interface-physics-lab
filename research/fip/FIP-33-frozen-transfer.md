# FIP-33 · One calibration across 38 other delays
Source: Zenodo 5146074, FIP-07 gate calibration and FIP-32 sequence pairs. We froze the predicted probability difference for each pair at delay 500 and tested all 38 larger delay settings in the same archive. The six target pairs use held-out words. The empirical persistence comparator has the advantage of measuring the actual target words at the reference delay.

| Forecast | RMSE over 228 signed contrasts |
|---|---:|
| Assume no order effect | 0.37974 |
| Carry model forecast from delay 500 | 0.03013 |
| Carry measured contrast from delay 500 | 0.02703 |

For four large-contrast pairs, the sign agreed in 152/152 comparisons. For two predicted near-zero pairs, 74/76 observations fell within ±0.05, with both exceptions in XXIXXX / XXXIXX (−0.05469 and +0.05957). Across all 38 settings the second near-zero pair stayed between −0.03321 and +0.04395. The test addresses contrasts of a single readout, not equality of complete quantum channels. These repeated measurements in one known dataset do not establish an independent replication or a universal invariance. The structural forecast is informative when the target words have not been measured; here measuring them once gave slightly lower descriptive RMSE. The size of that advantage was not tested for statistical significance.

Run frozen_swap_transfer.py then plot_frozen_transfer.py. The JSON retains all signed errors. Next discriminating test: compare structural predictions for previously unmeasured words against a baseline derived from the same calibration words, with no target observations available to either model.
