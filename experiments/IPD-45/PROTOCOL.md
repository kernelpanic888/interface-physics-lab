# IPD-45 — Ridge sensitivity of the residual-feature ranking

Reuse the IPD-44 data, transforms and scores at all three anchors. Fit ridge strengths .0001, .001, .01, .1, and 1 for baseline and all four supplements. Pair each supplement with the raw baseline at the same penalty. Replay all 150 IPD-44 aggregates at .01. Report mean changes and counts by anchor and ridge, with focus on whether the core leads and difference-minus-low remains negative at the middle anchor. The grid is a sensitivity test without model selection or independent validation.
