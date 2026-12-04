# IPD-27 — Different band weights improve the middle at the same lags

| Gain of band difference | Weak D | Middle D | Strong D |
|---:|---:|---:|---:|
| 0 | .7691 | .4963 | .6290 |
| .25 | .7710 | .5092 | .6317 |
| 1 | .6816 | .5746 | .6256 |

At gain 1, middle D improved in all four existing networks, by .039–.117. Weak D fell in three; strong D fell in R11 and improved in the other three. Gain .25 preserved weak and strong means approximately and gave a smaller middle gain in three of four networks. Gains were fixed before this run. The two-lag history, mixed forecast target, training scale, common coefficient penalty, source exclusion and evaluation rows are held fixed. The difference feature gives the estimator freedom to assign different coefficients to the two bands and changing gain changes its effective penalty. The middle inequality persists in the means at gain 1. An exploratory offline intervention on the estimator, with assumed mapping and no physical causal identification or holdout.

All 12 zero-gain runs reproduced IPD-26 mixed-two at ridge .01. All 36 aggregates replayed from 42 saved ranks per run.
