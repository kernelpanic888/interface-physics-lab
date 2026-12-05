# IPD-93 — Static phase reversal does not establish a reduced dynamical sign reversal

Held-out results across two evaluation repeats of 20 configurations. Coefficient signs count distinct training fits.

| Anchor | Harmonics | Median relative MSE | Held-out improvements | Negative first coefficient | Positive second coefficient |
|---|---:|---:|---:|---:|---:|
| Weak | 1 | 1.00004 | 18/40 | 9/20 | — |
| Weak | 2 | 1.00006 | 18/40 | 10/20 | 10/20 |
| Middle | 1 | 1.00050 | 5/40 | 11/20 | — |
| Middle | 2 | 1.00131 | 4/40 | 10/20 | 14/20 |
| Strong | 1 | 1.00183 | 5/40 | 5/20 | — |
| Strong | 2 | 1.01041 | 5/40 | 1/20 | 7/20 |

The middle first-harmonic coefficient sign is inconsistent, and neither model generalizes predictively across repeats. The observed group ordering cannot be interpreted as evidence of a negative physical coupling coefficient or an inferred first-harmonic sign reversal. This is a negative result for the tested coarse phase-only regression; the data remain compatible with richer amplitude/phase dynamics. All 540 evaluation rows and input hashes retained.

Next compare a local cross-frequency locking model using sin/cos of twice the half phase minus core phase, with and without amplitude-weighted neighbor interactions. Hold out repeats and compare graph terms to the local-only model, to test whether the failure reflects omission of the dominant local 2:1 phase constraint.
