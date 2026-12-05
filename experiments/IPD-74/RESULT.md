# IPD-74 — The simulated residual contains a stronger half-frequency penalty

Mean changes relative to the core-only model, ten configurations per cell.

| Steps | K | Full residual | Matched half | Matched complement |
|---:|---:|---:|---:|---:|
| 4 | .05 | −.14618 | −.15377 | −.04558 |
| 4 | .10 | −.27281 | −.19593 | −.10516 |
| 4 | .50 | +.06937 | +.01342 | +.06497 |
| 4 | 1 | +.04870 | +.00586 | +.02596 |
| 8 | .05 | −.09851 | −.09985 | −.01692 |
| 8 | .10 | −.30009 | −.20842 | −.15686 |
| 8 | .50 | +.05624 | +.00677 | +.06237 |
| 8 | 1 | +.06452 | +.02274 | +.03607 |

Both resolutions show the larger mean matched-half penalty at K=.10, but the complement worsens all ten there too. The half component also impairs weak K=.05 substantially, unlike the smaller average weak effect in measured IPD-66. The model therefore captures part of the observed spectral pattern without reproducing its full structure. Nominal K is not a calibrated experimental index.

Replayed 80 core references and checked all 320 ranks and means against saved scores, raw-record hashes, projection orthogonality, reconstruction and energy equality. Next use the simulation's available full dynamical state: check how much the dip in a voltage-only predictor changes when the hidden x and z voltages are also observed, and separately quantify the true coupling term from the model. This tests an observation-limited mechanism under known physics.
