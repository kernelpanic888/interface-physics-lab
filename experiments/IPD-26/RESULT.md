# IPD-26 — Separate spectral inputs improve the middle mean with an endpoint trade-off

Mean D across R11–R14 at ridge .01 and identical forecast targets:

| Predictor | Weak | Middle | Strong |
|---|---:|---:|---:|
| Mixed signal, two lags | .769 | .496 | .629 |
| Mixed signal, four lags | .673 | .514 | .662 |
| Separate bands, two lags each | .681 | .572 | .613 |

The split model improved middle D by .058 versus the equal-feature-count control on average, with improvement in 3/4 networks and a decrease of .018 in R12. At ridge .001 and .1 the middle mean also increased versus mixed-four, in all four networks at each ridge. At the primary ridge, strong D decreased versus mixed-four in all four networks. Weak D fell relative to the original mixed-two on average. This shows estimator representation matters within these recordings, with a trade-off and no general improvement claim. Matched feature count does not equalize lag span, covariance or shrinkage. Splitting uses whole-record offline projections. Physical cause and channel ordering remain open.

All 12 primary mixed-two baselines replayed IPD-25. All 108 D aggregates verified from saved ranks. Existing suite: 37 tests and five subtests passed. No new networks examined.
