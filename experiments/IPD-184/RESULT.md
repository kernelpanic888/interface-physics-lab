# IPD-184 — The independent star does not replicate the original trough consistently

All four remaining full archives from Zenodo 14146078 were downloaded; advertised MD5 values matched. Every data member was read and CRC-validated. R70 has an empty Exp_1 directory; all other available groups contain 202 records. The initial R70 inventory assertion failed because it counted only nonempty directories; corrected before any phase or edge-score calculation. All 2,222 new records were eligible. Together with R55 this gives 2,828 records, 28 repeat/direction groups, 1,365 supported records scored under six possible hub assignments (1,022 newly scored). Phase-only choices for each resistance were committed before its new D fits.

| Resistance | Eligible phase rows | Supported weak / middle / strong | Matched ordered groups | Middle trough (hub 1) |
|---:|---:|---:|---:|---:|
| 55 | 606 | 66 / 27 / 250 | 6/6 | 0/6 |
| 60 | 606 | 121 / 10 / 159 | 5/6 | 0/5 |
| 65 | 606 | 67 / 0 / 138 | 0/6 | unavailable |
| 70 | 404 | 48 / 0 / 110 | 0/4 | unavailable |
| 75 | 606 | 127 / 29 / 213 | 3/6 | 1/3 |

Mean D on supported records (conditional column 1 hub):

| Resistance | Weak | Middle | Strong |
|---:|---:|---:|---:|
| 55 | .9545 | 1.0000 | .9822 |
| 60 | .9860 | 1.0000 | .8477 |
| 65 | .9982 | — | .8791 |
| 70 | 1.0000 | — | .8038 |
| 75 | 1.0000 | .9069 | .7283 |

Missing middle support is not evidence for or against a middle trough. R65 and R70 pass from low to high core order without a sampled record in the frozen middle-state interval. At R75 only descending groups support it. For the 14 fully matched groups, strict trough counts for hub columns 1–6 are 1,3,4,6,7,1. Mapping-independent replication is absent: even the most favorable fixed assignment has only seven strict troughs. These are conditional, descriptive results with correlated sweeps on a single star apparatus. The independent mapping audit IPD-182/183 favors column 1 by frequency ranking but fails its frozen quantitative test. No definitive topology mapping is asserted.

The original recognition trough is therefore neither inevitable at matched core-order states nor consistently reproduced on this independent apparatus. The result narrows generality of the proposed mechanism. It also suggests that the combination of core coherence and half-band grouping, network topology, estimator and intrinsic dynamics matters. It cannot determine which physical cause generated the 28-node trough.

Reproduce with scripts/check_ipd184.py <archive> phase <resistance>, then score <resistance>. Full archive checksums, 2,222 phase rows, selections and 1,022 newly scored supported records retained in results/IPD-184-star-R*. Original ZIPs locally in outputs/ipd183. Source [Zenodo 14146078](https://doi.org/10.5281/zenodo.14146078) · [Leyva et al. 2012](https://doi.org/10.1103/PhysRevLett.108.168702).

Next: compare half-band grouping and spectral conditioning jointly as predictors of D across source apparatus and resistance, under fixed mapping assumptions and leave-one-resistance-out evaluation; request actual channel mapping for a definitive physical comparison. No new causal hardware measurements available.
