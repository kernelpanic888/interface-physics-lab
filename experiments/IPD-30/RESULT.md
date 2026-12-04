# IPD-30 — Stability gate removes the known R11 failure in retrospective replay

At R11 strong, gain 1 reduced the validation forecast MSE from .000223 to .000116, but mean blockwise rank correlation fell from .975 to .878. The frozen stability gate selected gain zero and recovered the baseline D. All four networks met the .02 endpoint criterion and improved in the middle. Mean paired D change was 0 at weak, +.05444 at middle, +.00245 at strong. The R13 middle gain shrank versus IPD-29 and its small strong gain was foregone.

This was tested on previously inspected configurations and the gate was motivated by the known R11 failure. Agreement of ranks across blocks is an unlabeled diagnostic, not validation of physical links. The blocks share fitted coefficients and offline spectral preprocessing. No new networks examined. All 96 validation losses replayed IPD-29, all 96 stability means independently reconstructed from exported block scores, and all 12 selections verified.
