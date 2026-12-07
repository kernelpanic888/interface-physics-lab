# The calibrated response transfers only over part of the recorded delay range

Frozen FIP-110 coefficients were applied to separately acquired scans from Zenodo 21922738, without any fit to their outcomes. All sixteen Test and Validation members were downloaded by HTTP range and verified against ZIP CRCs. The source notebook, cell 54, splits each test acquisition into alternating rows for these two folders; we recombined them into eight 100-point scans. Each combined scan has 100 distinct bias coordinates in the source's 0–5 MHz coordinate. The FIP-110 calibration file stores current in amperes and uses a conversion, while these files store already converted coordinates. All outcomes below use the corrected readout values. Delay settings are identified by filenames.

Mean absolute prediction errors (percentage points):

| Delay (microseconds) | Delay-scaled harmonic | Unscaled harmonic | Delay-scaled source cosine | Frozen training mean |
|---:|---:|---:|---:|---:|
| 0.05 | 27.26 | 39.89 | 27.58 | 31.47 |
| 0.15 | 9.50 | 41.85 | 10.38 | 32.48 |
| 0.25 | 5.79 | 41.85 | 6.37 | 27.60 |
| 0.35 | 14.00 | 14.00 | 15.08 | 30.88 |
| 0.45 | 24.61 | 25.40 | 26.17 | 28.37 |
| 0.55 | 34.03 | 37.61 | 35.38 | 29.96 |
| 0.65 | 41.81 | 31.04 | 43.65 | 28.92 |
| 0.75 | 46.25 | 36.80 | 48.01 | 31.13 |

The primary same-delay comparison improves on the frozen mean but has 14.00-point error versus 2.16 points within the earlier calibration. The saved records also label different gate_time values (0.4 versus 0.05), so same sensing delay does not establish an identical pulse experiment. The unchanged delay-scaled model beats the mean at five delays of eight and loses at all three longest delays. This is a negative result for transfer across the entire tested delay range. The source cosine also fails there. The model assumed a stable effective phase origin, visibility, readout and linear accumulation from the nominal delay. This result alone cannot identify which assumption fails.

No hardware code or serialized Python object was executed. bias_transfer.py reads pinned numeric byte buffers using pickletools; bias_transfer.json records all predictions and member hashes. Raw downloaded members and directory remain locally under outputs/fip108. The next discriminating step is to fix a model using the separately supplied Train scans only, then evaluate the same Test/Validation acquisitions as a descriptive comparison (their outcomes are now known). A genuinely prospective result requires new held-out acquisitions, and the FIP-104 Y-only intervention still requires its own logged commands. [Source](https://doi.org/10.5281/zenodo.21922738).
