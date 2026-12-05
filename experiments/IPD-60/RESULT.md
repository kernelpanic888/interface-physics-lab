# IPD-60 — Channel alignment matters more at the strong endpoint

Mean changes in D across ten configurations. The rotated column averages four fixed rotations, reused across configurations.

| Anchor | Aligned minus core | Rotated minus core | Rotated minus aligned | Rotated losses vs core |
|---|---:|---:|---:|---:|
| Weak | +.02826 | +.03021 | +.00195 | 10/40 |
| Middle | −.18842 | −.16516 | +.02326 | 40/40 |
| Strong | +.06244 | −.08090 | −.14334 | 37/40 |

At middle, every tested rotation still degrades D relative to the core. The four rotation means range from −.18090 to −.14973. At strong, rotating changes the mean effect from a gain to a loss for all four seeds. Thus scalar pooled spectrum and covariance eigenvalues do not suffice to account for the strong benefit in this experiment. Channel orientation matters there, and disrupting orientation alone fails to remove the middle penalty.

All 30 aligned results replayed and all 150 rank vectors and means were recomputed from saved scores. Rotation preserves per-bin pooled power and covariance eigenvalues, but alters channel-level powers and their alignment with the core. Next use channel sign flips that keep each channel's power spectrum unchanged, to test whether relative polarity and cross-channel association contribute to the strong benefit.
