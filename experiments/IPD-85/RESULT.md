# IPD-85 — Candidate inverse filters recover nominal traces but worsen real equation fit

Median nine/17-sample nominal weak-equation residual on the interior of records.

| Data | Response | Regularization | 9 | 17 |
|---|---|---:|---:|---:|
| Simulation | Raw | — | .000663 | .000341 |
| Simulation | Forward filtered | — | .490357 | .514609 |
| Simulation | Forward inverse | 1e-6 | .001628 | .000348 |
| Simulation | Zero-phase filtered | — | .500647 | .534633 |
| Simulation | Zero-phase inverse | 1e-6 | .064805 | .004586 |
| Measured | No inverse, calibrated | — | .216512 | .204040 |
| Measured | Forward inverse | 1e-2 | .607497 | .327630 |
| Measured | Forward inverse | 1e-4 | .814042 | .367596 |
| Measured | Forward inverse | 1e-6 | .842369 | .365667 |
| Measured | Zero-phase inverse | 1e-2 | .540207 | .422773 |
| Measured | Zero-phase inverse | 1e-4 | 1.060313 | .932063 |
| Measured | Zero-phase inverse | 1e-6 | 1.050187 | .790446 |

Simulation inverse recovery is validated against known underlying trajectories; at 1e-6 the median relative recovery errors are .000285 (forward) and .003925 (zero phase). No tested inverse improves real held-out nominal equation residuals. Inversion can amplify measurement noise and is sensitive to the actual response, initial conditions and other unmodeled transformations. The result does not establish which filter direction was used; graph labels were not consulted. All inverse levels, gate coverage and per-channel measurements retained.

Do not treat these inverses as calibrated preprocessing for measured topology recovery. Continue by comparing the continuous ramp with the measured phase and rank curves, including the documented filter as a separate sensitivity control.
