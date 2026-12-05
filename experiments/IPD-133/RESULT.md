# IPD-133 — Per-leaf zero-index frequency calibration
Protocol 512f135. Initial path failure preserved (ATTEMPT-1.md and hashes); corrected data path and complete fresh run. 4,368 rows; 1,848 generated trajectories, all size/hash verified, no integration failures. Leaf peak frequencies 1163–1173 Hz. Raw simulation locally preserved.

| Index | Mode | Half cosine mean | Core cosine mean | Half occupancy | Peak parity occupancy |
|---|---|---:|---:|---:|---:|
|5|Measured|-.0568|.3348|.0535|.0168|
|5|Original nominal|.0339|.6640|-.0333|-.0013|
|5|Per-leaf nominal|.0382|.5957|-.0318|.0004|
|20|Measured|-.3237|.9007|.3216|.1414|
|20|Original nominal|.0077|.9324|-.0324|-.0747|
|20|Per-leaf nominal|-.0388|.8882|.0392|-.0545|
|95|Measured|.1103|.9806|-.1144|-.0995|
|95|Original nominal|.9240|.9985|-.9756|-.9659|
|95|Per-leaf nominal|.9217|.9976|-.9755|-.9659|

Middle negative half cosine fraction rises from 270/560 to 326/560, but measured 242/280 and parity occupancy remains negative in model. Strong discrepancy persists. On R1/R11, doubling substeps to 16 changes middle per-trajectory half cosine median absolute .1638 and parity occupancy .1111; strong median differences zero. Numerical/chaotic sensitivity is non-negligible; individual trajectory phase should not be interpreted as converged. This independently calibrated clock variation is insufficient, not proof against other physical parameters.

Next: convergence/ensemble test on R1/R11 across 8/16/32/64 substeps and additional initial states, comparing aggregate sign and occupancy. Only after numerical robustness evaluate physically documented circuitry or independently calibrated parameter changes.
