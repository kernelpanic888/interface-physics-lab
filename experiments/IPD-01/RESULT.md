# IPD-01 R1 — empirical record (preserve even if negative)
Source: user-provided IPD-01-results.zip, SHA-256 2017f1652299e295cef5c4c48f4a6f843b6bf56e63a96a119f141b24247a5545.
Original run commit e87d4a71e32cfe9efe7889044f7cda5adb812138. 103 recorded-file hashes in run.json; 5959 windows per method, 17877 total scores. Zero index 0 as operational assumption.

| Method | AUC | FPR | Spearman rho |
|---|---:|---:|---:|
| Residual | 0.5242573973 | 0.0169491525 | 0.7580896913 |
| Persistence | 0.9970611893 | 0.1016949153 | 0.8178450786 |
| Correlation | 0.9701235277 | 0.0508474576 | 0.9944903902 |

Residual hypothesis failed the proposed AUC >= 0.8 criterion. Keep this result, not just successful methods. Raw signals not supplied to the assistant; metrics are recalculated from uploaded windows.csv, not a second run on voltages. Dependent windows and one zero test recording limit inference. No causal topology or onset prediction established. Exact result archive and reader v0.2 retained locally, not yet imported into Git.
