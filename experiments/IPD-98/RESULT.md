# IPD-98 — Changing graph-mode energy allocation transfers part of the recognition loss

Mean across all 20 configurations. Each intervention preserves total added half-residual energy exactly.

| Recipient | Edit | D | ΔD | Test high share before | After |
|---|---|---:|---:|---:|---:|
| Middle | Original | .49646 | — | — | — |
| Middle | Graph share from strong | .59649 | +.10003 | .36128 | .02597 |
| Middle | Random subspace share | .49663 | +.00018 | .22999 | .23650 |
| Strong | Original | .63342 | — | — | — |
| Strong | Graph share from middle | .53833 | −.09509 | .02597 | .36128 |
| Strong | Random subspace share | .62389 | −.00954 | .23650 | .22999 |

Middle graph redistribution improves all 20 configurations and exceeds each configuration's mean random control. Strong redistribution worsens 19/20. These are directional digital interventions on the spatial spectral content at fixed total energy, supporting a contribution of high graph modes to the middle estimator impairment and its recovery. Random share changes are much smaller on average, so the control is not matched in the magnitude of energy reallocation. The mapping is assumed and the graph is used for editing; a physical cause of mode excitation remains open.

All 40 original cases replayed, 240 rank vectors and means independently verified, and energy and target share checks passed.

Next test the stability of transverse graph modes in the nominal physical circuit equations through the master stability variational system. Compare whether higher Laplacian modes are preferentially unstable in the intermediate interval, and whether this can explain the measured spectral redistribution. The synchronized-orbit approximation is limited in partially synchronized regimes.
