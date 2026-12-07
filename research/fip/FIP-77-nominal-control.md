# A target-aware nominal control nearly matches the calibrated forecasts

The ideal pulse menu places X and XXX at opposite points. Their vector sum vanishes. XX is opposite the initial preparation, and YYY is opposite Y. Affine weights in protocol 5a0c8ca0 express those relations using the four measured output anchors for each operation and file. No validation parameters were learned. Dates and observations are the same as FIP-76. Neither predictor is clipped.

| Primary validation subset | Calibrated RMSE (percentage points) | Nominal RMSE (percentage points) |
|---|---:|---:|
| All 70 branch-disjoint slots | 12.13 | 12.37 |
| XX | 15.39 | 15.15 |
| YYY | 9.86 | 10.51 |

Calibration wins on observed primary RMSE by 0.237 percentage points, on three of five dates, and on one of two preparations. Out-of-range probabilities: four calibrated and nine nominal. On all 90 slots the respective RMSEs are 11.75 and 11.98 percentage points. The advantage over a uniform average in FIP-76 mostly survives when replacing learned coefficients with their nominal values: this is compatible with ordinary preparation geometry accounting for most of that benchmark gap.

A separate comparison targets latent mean residuals of the fixed affine rules. For word coefficients c, subtract the sum of c² p̂(1−p̂)/(n−1) from squared observed residuals, combining repeated words first. This is an unbiased correction under independent binomial sampling of distinct word counts conditional on fixed calibration. Corrected primary mean squared errors are 0.003342 calibrated and 0.003040 nominal in squared probability units, reversing the ordering. Negative estimates in subsets are retained; they are possible for a noise-subtracted estimate. This metric differs from prediction against observed frequencies using noisy anchors. It does not show a significant difference. Drift, shared words across slots and reused dates limit inference. The data do not establish that learning the coefficients improves underlying geometry over nominal pulses.

Source receipts, word-level errors and per-date comparisons are in nominal_preparation_control.json; run nominal_preparation_control.py with the hash-pinned ion1605 directory. Next seek an independently characterized deliberate pulse offset where ideal and calibrated coefficients predict a resolvable difference before collecting or opening held-out data.
