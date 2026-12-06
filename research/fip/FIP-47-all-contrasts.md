# The calibrated correction failed to improve average contrast prediction
Using the six frozen FIP-46 within-run fits, we scored every eligible matched contrast. A pair-run comparison can share words with other comparisons, and words can recur across dates. Runs receive equal weight in the primary mean squared errors; the square root is taken last.

| Set | Pair-run comparisons | Fitted RMSE (pp) | Zero RMSE (pp) | Runs favouring fitted |
|---|---:|---:|---:|---:|
| All | 1368 | 7.7053 | 7.6689 | 3/6 |
| Exclude each selected pair | 1362 | 7.6877 | 7.6686 | 3/6 |
| Exclude either selected word | 1346 | 7.6658 | 7.6307 | 2/6 |

For a fixed signed forecast f and observed contrast y, the loss difference is f²−2fy. On summation each target word has a single signed coefficient c after accounting for reuse. Conditional on the calibration and assuming independent Bernoulli shots per word and across target acquisitions, the 95% Hoeffding radius for this aggregate is sqrt(log(40) sum(c²/n)/2). The observed fitted-minus-zero mean squared loss difference was +0.0000560 with interval [−0.0002687,+0.0003807] in squared probability units. This interval allows small improvements and degradations. Device drift or correlated target shots can invalidate its interpretation.

The large penalty on the selected extremes in FIP-46 shrinks substantially on the full inventory. Removal of every comparison involving the selected words leaves the average ordering unchanged. Selection noise alone is not identified as the cause. The evidence does not establish a transferable correction for small departures from nominal equality. These are nominally equal *readouts*, not necessarily equal channels. A different question now becomes relevant: which invariants are even identifiable given the available preparations and readouts? An explicit counterexample or identifiability condition can address this logically without treating this near-tie as physical equivalence.

Source hashes and retrieval location are recorded in FIP-37. Reproduce with all_ion_contrasts.py DATA_DIRECTORY then plot_all_ion_contrasts.py. Receipt includes target counts, predicted and observed contrasts, and the per-run squared error and bound contributions.
