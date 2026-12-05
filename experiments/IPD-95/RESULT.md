# IPD-95 — The complex envelope relation does not establish an effective coupling reversal

Median held-out relative complex MSE to persistence and improvement counts (40 comparisons per cell).

| Anchor | Linear | Local nonlinear / conjugate core | Local + graph | Graph vs local median ratio |
|---|---:|---:|---:|---:|
| Weak | .99936 (28/40) | .97930 (34/40) | .98083 (34/40) | 1.00043 |
| Middle | .99975 (31/40) | .99958 (22/40) | .99935 (22/40) | .99945 |
| Strong | .98122 (31/40) | 1.01519 (15/40) | 1.03300 (13/40) | 1.00052 |

There is a modest local nonlinear fit benefit at weak coupling, essentially no improvement from graph terms at middle, and deterioration at strong. The real neighbor coefficient has median +.1673 at middle and −.0053 at strong, with negative signs in 7/20 and 12/20 respectively; this does not support the proposed negative-middle, positive-strong effective interaction. All 720 rows, coefficients, and input hashes retained. The regression uses block averages over the target interval and is not a prospective forecast.

Next analyze the half-frequency component in graph Laplacian eigenmodes. Compare its spatial spectral distribution with the core and with the nominal simulated network. This can test whether the phase reversal reflects a redistribution toward high spatial-frequency graph modes rather than a scalar phase-force sign change.
