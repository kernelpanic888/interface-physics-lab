# IPD-66 — The isolated half-frequency residual recreates the middle penalty

Mean changes in D relative to core-only, R11–R20.

| Added signal | Weak | Middle | Strong |
|---|---:|---:|---:|
| Full low residual | +.03599 | −.23750 | +.06491 |
| Matched half-frequency residual | −.02998 | −.23278 | +.04131 |
| Matched remaining residual | +.01988 | −.02572 | +.12054 |

The half-frequency addition incurs nearly the entire mean middle loss of the full residual in this test, despite reduced energy. At matched energy it performs worse than the complement in every middle and strong configuration and nine weak configurations. Middle half-band addition loses in all ten cases; complement loses in eight but has a much smaller mean loss. The descriptive correlation between half-band phase margin (IPD-65) and the half-addition D gain is .327 at middle, .029 at strong, −.149 at weak (ten configurations per anchor). This is a localization of estimator sensitivity in recorded components, with the physical source and unique causal mechanism still open.

Replayed all 30 core values and recomputed all 120 ranks and means, with reconstruction and energy controls. Next manipulate only the half-frequency phase polarity using train-derived phase group labels: compare aligned, all-positive-group, and balanced reassignment controls at exactly the same per-channel spectrum.
