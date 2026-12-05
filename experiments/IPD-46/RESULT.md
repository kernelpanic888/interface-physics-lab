# IPD-46 — Removing within-source linear redundancy reverses the order

Mean change in D relative to the raw-voltage baseline across R11–R20, ridge .01.

| Transform | Supplement | Weak | Middle | Strong | Middle gains |
|---|---|---:|---:|---:|---:|
| unit | Core | -0.08466 | +0.02835 | +0.01025 | 7/10 |
| unit | Low | -0.00764 | +0.06388 | -0.07492 | 9/10 |
| unit | Sum | -0.04075 | +0.03060 | +0.01380 | 7/10 |
| unit | Difference | -0.05242 | +0.07548 | +0.00931 | 9/10 |
| whiten | Core | -0.03552 | +0.03665 | +0.01706 | 8/10 |
| whiten | Low | -0.02547 | +0.06554 | -0.04200 | 9/10 |
| whiten | Sum | -0.09812 | +0.04845 | +0.02222 | 9/10 |
| whiten | Difference | -0.08636 | +0.07747 | +0.01860 | 10/10 |
| project_unit | Core | -0.07875 | +0.09876 | -0.08880 | 9/10 |
| project_unit | Low | -0.00409 | +0.05162 | -0.04827 | 9/10 |
| project_unit | Sum | -0.01502 | +0.03727 | -0.04258 | 7/10 |
| project_unit | Difference | -0.03847 | +0.03654 | -0.08593 | 6/10 |
| project_whiten | Core | -0.08084 | +0.08506 | -0.05313 | 9/10 |
| project_whiten | Low | -0.01847 | +0.06671 | -0.02962 | 9/10 |
| project_whiten | Sum | -0.02672 | +0.04059 | -0.05250 | 7/10 |
| project_whiten | Difference | -0.02563 | +0.01240 | -0.04929 | 7/10 |

At the middle anchor, the difference-minus-low gap was +.01161 with unit scaling and +.01194 with whitening alone. It fell to −.01508 with projection followed by unit scaling, and to −.05432 with projection plus whitening. The difference-minus-core gap likewise changed sign under projection in both normalization settings. Thus projection was sufficient for the reversal under the tested settings. Whitening modified the size of the gaps after projection.

The manipulation changes the effective ridge penalty on the fitted model and leaves cross-source correlations. No physical cause follows. Next compare the gain in full-model forecast error with the changes in deletion scores for direct and alternative pairs, using the saved errors.

Replayed both earlier reference settings and checked all 510 D values against ranks independently recomputed from saved score arrays. All training covariance and orthogonality checks passed.
