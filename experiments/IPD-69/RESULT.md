# IPD-69 — The negative half-phase margin precedes the mean recognition minimum

All 101 nominal indices, three repeats, ten configurations (3,030 voltage recordings). D is fitted on repeat 1 and evaluated on repeat 3; the phase margin averages all three repeats. The half-band power fraction in this sweep pools channel powers before division, unlike the mean channel fraction in IPD-64.

| Configuration | Minimum D index | Minimum half-phase margin index | Spearman association across indices |
|---|---:|---:|---:|
| R11 | 18 | 16 | .2366 |
| R12 | 13 | 15 | .1858 |
| R13 | 20 | 11 | .0382 |
| R14 | 18 | 15 | .4337 |
| R15 | 17 | 16 | .2354 |
| R16 | 26 | 16 | .4288 |
| R17 | 24 | 13 | .5218 |
| R18 | 19 | 12 | .5429 |
| R19 | 25 | 15 | .0465 |
| R20 | 16 | 16 | .2567 |

The mean D curve has its minimum at index 18, the mean half-phase margin curve at index 16. Spearman correlation of these mean curves is .5638. All per-configuration correlations are positive, but two are below .05. Individual minima are separated by up to 11 nominal steps, so this signature alone does not locate the valley reliably. The phase margin increases to positive values while the second phase moment continues increasing. Repeated measurements across nominal indices are dependent and the association is descriptive.

Rechecked the ten original archive SHA-256 values, retained hashes for all 3,030 extracted recordings and replayed all 30 baseline values from IPD-44. Independently reconstructed all 1,010 rank vectors and D means. All unsmoothed curves and fitted matrices retained.

Next test the published circuit equations from the original Data in Brief article (DOI 10.1016/j.dib.2019.105012, saved source) in simulation. First verify the uncoupled oscillator's frequency spectrum and numerical convergence before moving to network phase and recognition tests. This distinguishes a physically grounded candidate from signal-editing effects. The experimental mapping and calibration remain unresolved.
