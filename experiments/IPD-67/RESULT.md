# IPD-67 — Aligning residual phase groups partially reduces the loss

Means across ten configurations. Random averages four count-matched masks.

| Anchor | Original D | Group-aligned D | Random-mask D | Original test moment | Group-aligned test moment |
|---|---:|---:|---:|---:|---:|
| Weak | .66013 | .63432 | .64882 | .15013 | .17543 |
| Middle | .49576 | .55715 | .54149 | .09452 | .25679 |
| Strong | .63241 | .56265 | .56862 | .29174 | .53251 |

At middle the group mask improves D in eight of ten configurations, by .06139 on average, versus .04573 for random masks. It does not restore the core-only D of .72854. The training phase moment increases to .57765 but the test moment only to .25679; group labels do not transfer perfectly across repeats. At strong, aligning the phase groups instead reduces D. This offline intervention preserves the individual channel Fourier powers, and its effects depend on alignment and the estimator. It does not establish a unique physical cause.

Replayed all 30 original results and independently verified all 180 rank vectors, means and flip counts. Next measure persistence of the learned half-frequency phase group labels between recordings, and test a within-record phase alignment as an explicitly offline upper-bound diagnostic.
