# The order survives recalibration more often than the thresholds

Keeping all four FIP-41 test words fixed, we independently fit each delay's 50 calibration words from the same transmon archive (Zenodo 5146074). The frozen calibration at 500 reproduces the four original probabilities. The archive contains none of the four target words: this is an audit of predictions, not a direct transmon measurement of them.

| Across 38 other fitted calibrations | Before final X | After final X |
|---|---:|---:|
| Minimum absolute contrast (pp) | 0.06 | 24.55 |
| Median (pp) | 3.28 | 45.88 |
| Maximum (pp) | 12.32 | 88.76 |
| Frozen threshold satisfied | 27/38 at ≤5 pp | 37/38 at ≥25 pp |

Both conditions held together in 27/38; the final X increased predicted absolute contrast in 38/38. Eight fits produced at least one out-of-range single-word probability; these are included. Across 10,000 conditional binomial refits at delay 500, the central 95% resampling ranges for absolute contrasts were 0.10–7.79 pp and 36.71–95.15 pp. Both thresholds held in 8,705/10,000. No singular refits; 1,036 had an unphysical probability. Fixed-word resampling conditions on the selected design, ignores correlations and does not correct for selection from 35 designs. Delay variation also includes calibration sampling noise. Neither fraction is a probability that the physical prediction will hold on a new device.

The FIP-41 number of target shots controls target measurement noise under its assumptions. It does not repair calibration uncertainty or confirm that contrasts are smaller/larger than the decision bounds. Preserve the frozen design as a falsifiable experiment. Treat its predicted ordering as more stable here than its numerical contrast sizes. A physically constrained calibration fit on the same input words could test the contribution of the linear inversion to instability, keeping all targets held out.

Reproduction: calibration_sensitivity.py /path/to/2103.03008.zip then plot_calibration_sensitivity.py. JSON stores raw calibration counts and all delay forecasts. FIP-36 output reproduced byte-for-byte after sharing the archive parser.
