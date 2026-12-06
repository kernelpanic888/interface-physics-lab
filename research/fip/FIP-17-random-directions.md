# FIP-17 — Does selecting weights help beyond the scale of the operation?

At the 0.05 worst-count RMS threshold, both X-elsewhere settings admit many randomly drawn formulas. The effect is especially pronounced on q0q5. The fixed-direction benchmark draws one normalized linear combination of nominal readouts for all preparations. The secondary benchmark draws independent directions for the 16 held-out preparations, sharing each direction across counts. Neither uses the measurements to select weights.

| Family | Fixed random passes /10000 | Per-preparation random passes /10000 | FIP-16 selected passes /3 |
|---|---:|---:|---:|
| q0q1 delay | 1 | 2 | 0 |
| q0q1 CNOT elsewhere | 0 | 0 | 0 |
| q0q1 X elsewhere | 3637 | 3141 | 3 |
| q0q5 delay | 0 | 0 | 0 |
| q0q5 CNOT+X elsewhere | 0 | 0 | 0 |
| q0q5 X elsewhere | 8500 | 8612 | 3 |
| RZX | 0 | 0 | 0 |
| RZZ | 0 | 0 | 0 |

For q0q5 X elsewhere, one selected rank performed near the 1.5th percentile of fixed random drift, the other two near the 58th and 67th. Passing the threshold in this family has little specificity. For q0q1 X elsewhere, three selected ranks reached approximately the 22nd, 9th, and 34th percentiles. Selection can help without establishing conservation. For RZX and RZZ all six selected ranks had smaller worst-count drift than any of the 10,000 draws in either benchmark. Their absolute drift was still 0.073–0.132 (threshold 0.05). Relative suppression and absolute stability distinguish different empirical properties.

The measure is uniform on the sphere in nominal Pauli readout coordinates; results depend on that geometry and share the same underlying records. Random weights quantify how special an observed magnitude is within that metric. The comparison cannot identify the physical cause or demonstrate transfer to a different calibration. Candidate ranks in FIP-16 have different fitted coefficients across folds. Random draws are not independent experimental replications.

Protocol ada861c7, source DOI 10.5281/zenodo.18759706. Run random_direction_audit.py with the archive path; it uses the FIP-16 receipt and source hash. The seeded computation reproduced its JSON byte for byte. The receipt includes each rank's percentile and exact isotropic mean-square change per repeat count. Next, test one independently specified physical observable across preparations and repeats, with its weights fixed independently of these outcomes; report measured units or calibration uncertainty and compare against an equally normalized changing observable.
