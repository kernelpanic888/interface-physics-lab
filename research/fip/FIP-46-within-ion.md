# Does an ion's own calibration predict deviations on longer sequences?

Each run contributed 226–238 calibration words of length at most six. Both optimization starts converged in every run. Only labels of eligible long words entered selection. All six selected pairs and signed numerical forecasts were frozen in commit 1b29bfb8 before scoring. The pair is run-specific; six rows do not repeat one intervention.

| Date | Shots per target word | Frozen Pplus contrast, pp | Observed, pp |
|---|---:|---:|---:|
| 2014-04-17 | 2850 | +4.06 | +2.74 |
| 2014-12-02 | 280 | +6.26 | +2.86 |
| 2015-02-09 | 300 | +4.43 | +9.33 |
| 2015-03-02 | 140 | −9.23 | +15.00 |
| 2015-03-19 | 20 | +7.94 | +5.00 |
| 2015-03-30 | 50 | −10.88 | −2.00 |

Signs agreed in 5/6. Pooled with equal weight per run, contrast RMSE was 10.89 pp for the ion-calibrated forecasts versus 7.71 pp for zero. The opposite sign on March 2 (both words length 32) is the largest miss. No simultaneous interval excluded either forecast, under independent binomial trials per word. The selected extremes can amplify calibration error; low shot counts also widen uncertainty. The results do not establish that the fitted rotations explain residual differences in the ion. A fair next diagnostic is to score all eligible pairs (including near-zero predictions) and to check stability of chosen extremes under resampling training counts; no reclassification of the present test.

Archive and verified hashes: FIP-37, pinned experimental supplement to Nature Communications 8, 14485. Code: within_ion.py design DATA_DIR, then score DATA_DIR; plot_within_ion.py. Target counts and intervals are in within_ion_result.json. FIP-43 reproduces unchanged after extracting the shared bounded model implementation.
