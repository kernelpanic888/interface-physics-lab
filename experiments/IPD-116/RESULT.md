# IPD-116 — State-conditioned envelope differences
Protocol a471137. 8,400 state rows across 4,200 record-mode-seeds; verified unique record keys. Both states required >=3 eligible blocks outside transition neighborhoods. Opposed-minus-aligned differences in within-record normalized medians:

| Index | Mode | Paired records | Networks | Leaf amplitude | Parent amplitude | Rotation | Positive leaf network medians |
|---|---|---:|---:|---:|---:|---:|---:|
|5|Measured|66|19|.101|.071|.199|10/19|
|5|Raw|161|20|-.063|.001|.409|8/20|
|20|Measured|78|20|.277|-.001|.159|13/20|
|20|Raw|254|20|-.293|.004|.650|2/20|
|20|Zero-phase|254|20|-.272|.005|.671|2/20|
|95|Measured|16|8|.105|-.111|.878|7/8|
|95|Raw|0|0|NA|NA|NA|NA|

Middle measured opposed residence has higher median local half-band amplitude in the eligible subset, whereas nominal raw has lower. The nominal opposed phase rotates faster relative to aligned in all 20 network medians; measured in 12/20. Parent difference near zero. This suggests an amplitude-dependent distinction between actual and nominal responses, but is descriptive and subject to strong coverage selection (78/280 measured; 254/560 nominal), offline labels, and envelope lag. Neither causal mechanism nor mapping established.

Next: test matched parent-drive amplitude bins and relative leaf amplitude across all classified blocks, without excluding no-switch records, to assess whether direction persists outside the selected subset.
