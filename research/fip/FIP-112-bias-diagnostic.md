# Phase and frequency corrections recover much of the lost transfer accuracy

All eight Train scans from Zenodo 21922738 were retrieved via byte ranges and verified against ZIP CRCs. Each has 100 points with distinct coordinates from the corresponding combined Test/Validation scan (zero exact coordinate overlap). The file hashes differ. The frozen diagnostic protocol uses these training responses only for fitting, though evaluation on the previously inspected FIP-111 test scans must remain descriptive.

Mean absolute error (percentage points) on the separate test acquisitions:

| Delay | Frozen | Fit gain/intercept | Add free phase | Add free frequency | Frequency multiplier |
|---:|---:|---:|---:|---:|---:|
| .05 | 27.26 | 7.37 | 4.23 | 3.31 | 1.500 |
| .15 | 9.50 | 8.96 | 4.57 | 3.35 | 1.160 |
| .25 | 5.79 | 5.43 | 4.22 | 3.31 | 1.020 |
| .35 | 14.00 | 13.79 | 3.14 | 3.04 | .995 |
| .45 | 24.61 | 21.41 | 5.36 | 2.95 | .955 |
| .55 | 34.03 | 28.65 | 8.41 | 2.83 | .940 |
| .65 | 41.81 | 28.38 | 14.16 | 4.61 | .915 |
| .75 | 46.25 | 28.88 | 19.53 | 7.53 | .915 |

Equal-delay means are 25.41, 17.86, 7.95 and 3.87 points. The fitted quadrature phase changes strongly with delay; the free-frequency multiplier decreases. At .05 the frequency search hits the upper bound, and the short observed arc does not tightly constrain phase, amplitude or frequency. These are mathematical descriptors of measured response. They are not direct measurements of a physical phase or coherence lifetime. The results show the frozen transfer loss can be substantially described by predictable-looking changes in the effective response, but each delay was independently calibrated in this comparison.

A stronger next check is a model with shared parameters across delays, estimated using only a subset of delay settings and predicting an entirely omitted delay. Use the fact that an effective frequency affine in delay is plausible when pulse durations and detuning contribute an offset, then compare with alternative models and quantify uncertainty. Such a model needs separate prospective evaluation before a physical mechanism is assigned.

Reproduce with bias_transfer_diagnostic.py and the downloaded Train members plus train_inventory.json (stored under outputs/fip108). The script uses static parsing of numeric pickle buffers without deserializing executable objects. Results and all coefficients in bias_transfer_diagnostic.json. Source [Zenodo 21922738](https://doi.org/10.5281/zenodo.21922738).
