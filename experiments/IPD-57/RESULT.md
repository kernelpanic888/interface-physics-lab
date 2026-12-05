# IPD-57 — Spatial concentration increases beyond the dip

Mean across 30 recordings per anchor, using unit-variance channels. Leading fraction measures the share of covariance in the strongest spatial component. Participation ratio gives the effective number of spatial dimensions.

| Band (Hz) | Leading fraction, weak / middle / strong | Participation ratio, weak / middle / strong |
|---|---|---|
| 250–499 | .063 / .111 / .352 | 25.08 / 19.81 / 5.10 |
| 500–749 | .057 / .523 / .913 | 26.00 / 3.49 / 1.23 |
| 750–999 | .059 / .141 / .422 | 26.12 / 18.37 / 4.20 |
| 1150–1180 | .185 / .751 / .971 | 11.00 / 1.61 / 1.06 |

In the implicated 500–749 Hz band, the middle recording falls strictly between the matched endpoints for both metrics in all 30 cases, with or without channel normalization. The band undergoes a sharp weak-to-middle concentration, larger than in neighboring bands, but continues to concentrate at strong coupling where recognition recovers. A mechanism consisting solely of a middle-specific maximum of spatial concentration is inconsistent with this signature. This diagnostic uses no topology labels and does not determine the physical origin of the dominant component.

All 90 recordings were hashed and all 720 rows passed covariance trace and positive-semidefiniteness checks. Next separate the low band's strongest spatial mode from its residual, then compare their ability to recreate the dip when added back to the core at matched energy. Learn the spatial direction on the training recording and transfer it unchanged.
