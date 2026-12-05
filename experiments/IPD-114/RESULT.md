# IPD-114 — Completed residence intervals
Frozen protocol a1bae79. 18,855 intervals, reconciled against every event-bearing record. All bounds verified. Units 10 ms blocks; values are pooled medians, not independent samples.

| Index | Mode | Aligned lo/mid/hi | Opposed lo/mid/hi | Networks with longer opposed midpoint | Conservative separation |
|---|---|---|---|---|---|
|5|Measured|4/6.5/9|4/7.5/10|16/20|0/20|
|5|Nominal raw|4/7/10|4/7/10|7/20|0/20|
|20|Measured|5/6.5/8|7/9/11|20/20|2/20|
|20|Nominal raw|6/8/10|5/7.5/10|4/20|0/20|
|95|Measured|8/10/11|2/4.5/6|0/10|0/10|
|95|Nominal raw|16/17.5/19|1/3.5/5|0/7|0/7|

Zero-phase filter agrees at index 20 and 95; all values retained in summary. Middle measured complete intervals have longer opposed midpoint in every network, but only two networks show conservative separation of medians across the transition-span uncertainty. The nominal driven response fails to reproduce the asymmetry. Complete intervals exclude censored residence, especially at strong coupling; they are not unbiased population lifetimes. This supports a duration contribution to the middle opposed occupancy, not an identified dynamical cause. Provisional graph mapping and offline phase estimate remain limitations.

Next: compare pre-transition local half-band amplitude and instantaneous relative phase velocity against matched nonswitch blocks, distinguish amplitude loss preceding the transition from loss during the transition, then test the result in measured-parent nominal responses.
