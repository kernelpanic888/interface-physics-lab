# IPD-02 — R1 empirical result, 2026-12-02

Archive: IPD-02-R1-20261202T212834Z.zip
SHA-256: 1b555483810b5f4664ad2b4e4f7cfa0405e03ff3ea584a86aa74f1c2331d61d2
Run commit: effba554f82d109bf6a3f6d859a4e97a63a8e056

101 conditions; 29 windows per condition per method; 14,645 score rows; 103 source hashes. AUC, FPR, TPR and Spearman recomputed from supplied windows.csv; AUC, FPR and rho match run.json.

| Method | AUC | FPR | TPR | Spearman rho |
|---|---:|---:|---:|---:|
| Persistence | 0.99787158 | 0.03448276 | 0.99137931 | 0.81763541 |
| Cross gain | 0.99701546 | 0.03448276 | 0.96655172 | 0.88067560 |
| Correlation | 0.97885850 | 0.06896552 | 0.92206897 | 0.99442050 |
| Two-sided residual | 0.73863258 | 0.03448276 | 0.42448276 | -0.36930693 |
| Residual | 0.51280618 | 0 | 0.16896552 | 0.75508445 |

Cross gain passes numerical targets on exploratory R1, but not independent validation. Persistence slightly outperforms it. Two-sided residual misses the AUC target. Preserve all outcomes.

Cross-gain threshold = -1.5480468131854443; an alarm does not imply positive predictive improvement. Median gain at index 0 is -2.166436, at index 20 is 0.841009, at index 100 is 2.507706.

Limitations: dependent windows, one held-out zero record; raw voltage files not supplied to reviewer; zero index operational assumption; per-record first-half fitting uses coupled regime data. No causal topology or onset prediction established. R1 is exploratory because it informed the method.

Next: replicate unchanged IPD-02 protocol on R2, with its own zero training/calibration repeats. Do not select thresholds after viewing test results. Reader v0.4 locally preserves previous sections and embeds the original R1 result ZIP; full reader and ZIP are not uploaded to Git in this commit.
