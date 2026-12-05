# IPD-58 — The low-band residual causes the larger middle loss in offline mixtures

Mean D across R11–R20, training on repeat 1 and evaluation on repeat 3.

| Input | Weak | Middle | Strong | Middle ΔD vs core |
|---|---:|---:|---:|---:|
| Core | .69010 | .72854 | .59110 | — |
| Core plus original low band | .74075 | .48125 | .68705 | −.24728 |
| Core plus matched leading mode | .69191 | .62177 | .63634 | −.10677 |
| Core plus matched residual | .71331 | .54135 | .66308 | −.18718 |

Both matched additions reduce middle D in every configuration. The residual is more disruptive than the leading spatial mode in 9/10 configurations, at equal added total energy within each individual recording. Their mean endpoint changes are positive. Energy targets differ across anchors and per-channel energy is unconstrained. This demonstrates sensitivity to the residual in offline mixtures and leaves its physical origin open.

Verified projection reconstruction, orthogonality and energy matching, and recomputed all 120 ranks and D values from stored matrices. Next cross the residual's recording anchor with the core's anchor within each configuration, using a single fixed energy ratio across anchors. This can test whether the penalty follows the residual, the core, or their combination.
