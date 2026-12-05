# IPD-148 — Full ascending trajectory reproduces the joint three-anchor pattern
Protocol 38e350f, audit 61cdba8. All 36 exact-state continuations finished 75 additional settings; all 2,700 voltage records and 36 state tables passed size/hash audit (2,736 hashes). Combined with IPD-147, 18 held-out graphs, 2 repeats each, 96 ascending settings without initial-state resets.

|18 graphs|Measured|Independent .30|Ascending .30|
|---|---:|---:|---:|
|D5/20/95|.7817/.4870/.6914|.7217/.5562/.8018|.7214/.5089/.7178|
|Signed half graph margin 5/20/95|−.0360/−.1536/+.3318|−.1501/+.1034/+.1634|−.1670/−.1548/+.2145|
|D dip|18/18|17/18|18/18|
|Middle negative, strong positive margin|18/18|1/18|17/18|
|Both D dip and phase reversal|18/18|1/18|17/18|
|Leaf half cosine 5/20/95|−.0599/−.3229/+.0943|−.1080/−.7882/+.7652|−.1312/−.9531/+.4549|

A full model signature now transfers to 17/18 configurations under ascending history, while independent starts fail that joint criterion in 17/18. IPD-149 separately demonstrated a same-seed, matched-duration path effect on middle graph margin. Model mean D is close but not identical; quantitative phase organization and leaf opposition differ substantially. No independent gain calibration, channel mapping, or physical intervention is available. This is a candidate mechanism reproducing a target pattern, not proof that the hardware's dip is caused by the same path-conditioned state.

Next: test phase-only transplantation between matched constant and ascending middle trajectories. Determine whether the signed phase organization is sufficient to transfer recognition performance while preserving the recipient spectral amplitudes and core. Then test experimentally constrained parity/mode characteristics against the actual voltage data, retaining model mismatches.
