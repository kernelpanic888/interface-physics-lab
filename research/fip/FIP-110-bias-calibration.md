# A calibrated bias-to-response prediction on measured superconducting-qubit data

The distinct Zenodo 21922738 calibration record recovered in FIP-109 supplies 100 bias coordinates and 100 corrected readout probabilities. The source notebook v4_QSP_DC_and_IQPE.ipynb, cells 43 and 47–50 (zero-based), specifies a 0.35 microsecond delay, 5000 shots per command, and the post-acquisition coordinate conversion x=(10^6 Bias+9)/31 in the author's MHz coordinate. It compares the corrected response with (1+cos(4 pi x/5))/2. The scale and offset were selected in the source calibration and are not independently measured by our analysis.

Using the frozen FIP-110 protocol, 76 of 100 points lie within x in [0,5]. Alternating half-unit sectors allocate 43 points to training and 33 to test. The remaining 24 points are retained in the receipt but excluded from scoring.

| Predictor | Held-out MAE (percentage points) |
|---|---:|
| Fixed-frequency harmonic with training amplitude, phase and offset | 2.161 |
| Author's unchanged cosine | 2.439 |
| Training mean | 26.174 |

The fitted intercept is 0.51135, cosine coefficient 0.46411 and sine coefficient 0.00276. These coefficients describe the readout response in the stated coordinate. They do not establish that the coordinate independently measures physical phase. The apparent performance is conditional on a conversion chosen using the source calibration; even within-scan held-out scores are not independent of that choice. The result supports the usefulness of the specific model for interpolating this calibration, without establishing an invariant under new interventions.

Reproduce: bias_calibration.py with calibration.pkl recovered via FIP-109. The script verifies SHA256 before reading numeric buffers through static pickle opcode parsing, and does not execute serialized objects or hardware code. The full per-point predictions and eligibility are in bias_calibration.json. The next independent check should use separately acquired validation and test records in the same source, after identifying their bias labels, acquisition times and readout processing. [Data and notebooks](https://doi.org/10.5281/zenodo.21922738).
