# IPD-06 — R1–R6, 2026-12-02

Archive: IPD-06-20261202T225003Z-15383.zip
SHA-256: dc59d810929ed66a8408d620cb023f5d3577aea4fc8f09842c74f6cc2d10ca2f
Run commit: 4a7670a72f4a7bbd787e7e699b4c05df3c03fb82

ZIP CRC passed; experiment and tee exit codes 0; all 23 tests passed according to run.log. Seven archive MD5 values match saved Zenodo metadata. 78 input SHA-256 hashes, 4,536 local evaluations, 108 metric groups, 648 association rows, 1,260 held-network predictions. Both ridge models independently refitted from exported local rows; maximum prediction difference 5.98e-14. Local D group means also reproduced. Raw voltages and pair scores not supplied, so original model fitting, PLV, AUC/AP and individual D calculations not independently reproduced from physical data.

## Held-network prediction

| Network | Baseline MAE | Geometry MAE | Improvement |
|---|---:|---:|---:|
| R1 | .307044 | .308328 | -.001284 |
| R2 | .303263 | .304801 | -.001538 |
| R3 | .330721 | .330317 | +.000403 |
| R4 | .313185 | .311922 | +.001263 |
| R5 | .313501 | .313121 | +.000381 |
| R6 | .289745 | .291032 | -.001288 |
| Mean | .309576 | .309920 | -.000344 |

Negative exploratory outcome: selected geometry features did not improve mean MAE in the fixed ridge model. Not a general refutation of geometric effects.

## Conditional local D

| Network | 0 | 5 | 10 | 20 | 50 | 100 |
|---|---:|---:|---:|---:|---:|---:|
| R1 | .5585 | .6441 | .6830 | .5625 | .5876 | .6774 |
| R2 | .5540 | .7976 | .6640 | .3603 | .5857 | .6810 |
| R3 | .4865 | .7228 | .6566 | .4092 | .5281 | .6703 |
| R4 | .4908 | .7592 | .7814 | .5351 | .6694 | .6452 |
| R5 | .4844 | .7775 | .5901 | .5426 | .5551 | .6902 |
| R6 | .5413 | .6038 | .5359 | .4403 | .6657 | .6718 |

At index 20 D is below both 5 and 100 in all six configurations. This is post hoc and needs a fixed independent test. Mean D over six networks: .519264, .717513, .651842, .475004, .598619, .672637. Mean edge PLV: .085314, .462096, .752874, .946136, .980426, .990209. Mean within-condition Spearman D vs PLV across 30 nonzero network/condition groups is +.367630 (descriptive). Between-condition and within-condition relationships differ. No causal inference.

Suggested IPD-07: freeze contrasts D(5)>D(20) and D(100)>D(20) on unused R7–R10, report all outcomes and sensitivity across repetitions. Same apparatus, mapping assumption, dependent edges, sparse nominal coupling grid and exploratory analysis limit claims.

Reader v0.9 includes bilingual measured SVG, two original plots, tables and exact eighth ZIP; previous seven embedded ZIPs preserved byte-for-byte. Full reader and archives remain separate from this commit; browser rendering not verified.
