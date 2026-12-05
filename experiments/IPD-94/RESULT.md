# IPD-94 — Local cross-frequency and amplitude terms do not generalize

Held-out medians across 20 networks and two repeats. Improvement counts use MSE strictly below comparator.

| Anchor | Model | Relative to intercept | Improvement count | Relative to local | Improvement count |
|---|---|---:|---:|---:|---:|
| Weak | Local | 1.00728 | 12/40 | 1 | — |
| Weak | Weighted neighbors | 1.00781 | 11/40 | 1.00037 | 18/40 |
| Weak | Unweighted neighbors | 1.00687 | 12/40 | 1.00018 | 14/40 |
| Middle | Local | 1.00941 | 14/40 | 1 | — |
| Middle | Weighted neighbors | 1.01167 | 8/40 | 1.00249 | 13/40 |
| Middle | Unweighted neighbors | 1.01320 | 9/40 | 1.00145 | 10/40 |
| Strong | Local | 1.09786 | 6/40 | 1 | — |
| Strong | Weighted neighbors | 1.17618 | 4/40 | 1.05186 | 9/40 |
| Strong | Unweighted neighbors | 1.13042 | 3/40 | 1.00764 | 14/40 |

Including local 2:1 locking phase and amplitude does not produce a robust predictive reduced phase equation; neighbor terms yield no consistent additional benefit. The median first-harmonic coefficient at middle is positive with amplitude weighting and negative without it, so sign interpretation remains unsupported. All 720 rows, coefficient sets and input hashes retained.

Next test a complex-envelope amplitude equation that avoids explicit angle differentiation and has the rotational symmetry of half-frequency parametric locking. Compare linear, local nonlinear/conjugate-core, and graph-coupled terms across held-out records. This offers a distinct physical reduction rather than additional regressors in the failed angle-only model.
