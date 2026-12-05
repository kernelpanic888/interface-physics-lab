# IPD-99 — Nominal transverse stability suppresses high modes at intermediate coupling

For each of 121 effective couplings s=K lambda, three initial states and two timesteps were evaluated. Mean exponents for four/eight substeps change from +478/+459 per second at s=0 to −67/−91 at s=.5; all sampled mean exponents for s>=.5 are negative. At larger s they remain negative throughout the tested range.

Interpolated mode results across 20 graphs, three initial states and two resolutions:

| Nominal K | Positive exponents, lower 20 nonzero modes | Positive exponents, highest seven modes |
|---:|---:|---:|
| .05 | 2400/2400 | 753/840 |
| .10 | 2263/2400 | 0/840 |
| .20 | 1465/2400 | 0/840 |
| .95 | 172/2400 | 0/840 |

In the nominal synchronized-orbit linearization, the highest modes are all damped by .10, unlike the measured enhancement of high half-frequency graph modes at the middle anchor. This method concerns full synchrony, whereas the measured system has partial half-frequency synchronization, and assumes identical nominal oscillators and uncalibrated coupling. It does not rule out an instability of another orbit or a nonlinear mechanism.

All 726 exponents and split sums checked, interpolated graph-mode rows and source hashes retained. Next seek the fundamental periodic orbit in the nominal oscillator and compute Floquet multipliers of the transverse modes, specifically testing for an antiperiodic (period-two) instability near the intermediate interval. Preserve any shooting failures. This distinguishes the half-frequency instability hypothesis from the chaotic synchronized-orbit exponent.
