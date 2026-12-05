# IPD-45 — Middle improvement survives the ridge grid, feature ordering varies

Mean changes in D relative to the raw-voltage model at the same ridge strength across R11–R20.

| Ridge | Supplement | Weak | Middle | Strong | Middle gains |
|---:|---|---:|---:|---:|---:|
| 0.0001 | Core | -0.06598 | +0.09565 | -0.04801 | 9/10 |
| 0.0001 | Low | -0.02665 | +0.02665 | -0.03517 | 6/10 |
| 0.0001 | Sum | -0.09731 | -0.00653 | -0.01518 | 5/10 |
| 0.0001 | Difference | -0.04702 | +0.02114 | -0.04158 | 6/10 |
| 0.001 | Core | -0.07099 | +0.09738 | -0.08460 | 10/10 |
| 0.001 | Low | +0.00702 | +0.01354 | -0.06420 | 6/10 |
| 0.001 | Sum | -0.03063 | +0.02353 | -0.02917 | 7/10 |
| 0.001 | Difference | +0.01915 | +0.01245 | -0.08591 | 5/10 |
| 0.01 | Core | -0.08084 | +0.08506 | -0.05313 | 9/10 |
| 0.01 | Low | -0.01847 | +0.06671 | -0.02962 | 9/10 |
| 0.01 | Sum | -0.02672 | +0.04059 | -0.05250 | 7/10 |
| 0.01 | Difference | -0.02563 | +0.01240 | -0.04929 | 7/10 |
| 0.1 | Core | +0.01314 | +0.03789 | -0.01488 | 9/10 |
| 0.1 | Low | -0.01187 | +0.07056 | -0.02926 | 10/10 |
| 0.1 | Sum | +0.02393 | +0.00887 | -0.05401 | 5/10 |
| 0.1 | Difference | +0.01388 | +0.04850 | -0.02215 | 9/10 |
| 1 | Core | +0.04603 | +0.06366 | +0.01085 | 9/10 |
| 1 | Low | -0.00154 | +0.09727 | +0.00261 | 10/10 |
| 1 | Sum | +0.05479 | +0.00765 | -0.02452 | 6/10 |
| 1 | Difference | +0.03293 | +0.08752 | +0.00492 | 9/10 |

Core and low both improve mean middle D across the five tested penalties. Core leads through .01, and low leads at .1 and 1. Difference trails low at every point despite leading under unit scaling in IPD-43 at .01. The strong-regime costs shrink at ridge 1. These paired results apply to the observed configurations and do not establish which spectrum component drives the physical dynamics. Nested model selection and independent replication were outside this grid.

Replayed 150 IPD-44 values at .01. Recomputed and verified all 750 rank vectors and means from the retained scores. Next, cross projection and whitening as separate interventions at .01 to distinguish their contributions to the ranking change.
