# IPD-02 — R2 replication, 2026-12-02

Archive: IPD-02-R2-20261202T213843Z.zip
SHA-256: e99578be75a544ab67c2415cd29189a200e8106e2c4b49e57e9be8964d1ff7ae
Run commit: f9ef658c077410dec7e0c7c3b20dce22da4e229e

101 conditions; 29 windows per condition per method; 14,645 score rows; 103 source hashes. AUC, FPR, TPR, Spearman and alarm decisions independently recomputed from supplied windows.csv, matching reported AUC/FPR/rho and thresholds.

| Method | AUC | FPR | TPR | Spearman rho |
|---|---:|---:|---:|---:|
| Persistence | 0.99758621 | 0.03448276 | 0.99241379 | 0.57343040 |
| Cross gain | 0.98746730 | 0.03448276 | 0.95655172 | 0.75573675 |
| Correlation | 0.97369798 | 0.10344828 | 0.92620690 | 0.99408270 |
| Two-sided residual | 0.76520809 | 0 | 0.22137931 | -0.44054747 |
| Residual | 0.46928656 | 0 | 0.15 | 0.82207338 |

Cross gain passes prespecified AUC >= 0.8 and FPR <= 0.1 thresholds on R2. Persistence also passes and outperforms cross gain by AUC and TPR. Correlation misses the FPR target; both residual detectors miss the AUC target. Preserve every result. Cross gain threshold -1.606133613; median at zero -2.225296, at index 20 1.024323, at index 100 2.289641. An alarm is not equivalent to positive predictive improvement.

Limitations: 1/29 zero windows alarm for cross gain; dependent windows; one held-out zero record per network; R1/R2 same experimental dataset; per-record first-half fitting uses coupled regime data. Raw signals not supplied to reviewer; source archive R2.7z checksum not independently verified. Zero index remains operational assumption. No direct edge, causal identification, or prospective onset prediction established.

Next IPD-03: compare pairwise and conditional predictive edge scores against physical adjacency, with channel mapping verified before scoring; control indirect paths and compare against correlation. Freeze protocol before testing. Reader v0.5 locally embeds original ZIP and all five graphs, preserving R1 and IPD-01. Full reader and archives not committed here.
