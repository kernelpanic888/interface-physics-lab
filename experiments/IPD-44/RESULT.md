# IPD-44 — Within-channel residualization reverses the feature ranking

Mean change in D relative to the raw-voltage baseline across ten configurations.

| Supplement | Weak | Middle | Strong | Middle gains |
|---|---:|---:|---:|---:|
| Core | −.08084 | +.08506 | −.05313 | 9/10 |
| Low | −.01847 | +.06671 | −.02962 | 9/10 |
| Sum | −.02672 | +.04059 | −.05250 | 7/10 |
| Difference | −.02563 | +.01240 | −.04929 | 7/10 |

The middle difference-minus-low gap changed from +.01160 in IPD-43 to −.05432. Core led at the middle anchor after this transformation. Every supplement lost on average at the weak and strong anchors. The result is retrospective and combines two interventions, projection and whitening. Between-channel covariance and the ridge penalty can still influence the score. The physical mechanism remains open.

All 30 baselines replayed. Recomputed all 150 aggregates from archived scores and checked exact agreement with saved ranks. Training orthogonality and covariance checks passed. The repository suite passed 37 tests and 5 subtests.
