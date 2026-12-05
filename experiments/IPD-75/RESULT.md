# IPD-75 — Full-state generic prediction retains the dip; the known model recovers edges

Mean over ten simulated configurations, four-step integration.

| K | y-only D | Full-state lag D | Exact-derivative oracle D | Coupling/intrinsic RMS |
|---:|---:|---:|---:|---:|
| .05 | .86534 | .64851 | 1 | .01539 |
| .10 | .64451 | .53234 | 1 | .02178 |
| .50 | .93112 | .90024 | 1 | .02807 |
| 1 | .85003 | .86562 | 1 | .01840 |

Adding all three state variables to the same generic ridge predictor fails to eliminate the mean dip. The physical coupling derivative is small relative to intrinsic dynamics in every sampled regime; its relative norm is larger at K=.10 than K=.05, so the observed dip cannot be interpreted as an absence of coupling. The exact-derivative oracle recovers the ordering of edges at all four anchors, but the derivative was calculated with the known graph: this is an algebraic identifiability diagnostic, not independent topology reconstruction. At K=1 the average numerical rank is 26.9/28, mean coefficient error is .04177 and maximum coefficient error .08452, despite D=1. Exact synchronization can make some coupling coefficients non-identifiable.

Bitwise matched all 80 regenerated y trajectories to IPD-72, replayed all 40 baseline D values and independently recomputed all 120 D aggregates. Full state raw files retained locally and hashed. Next reconstruct coupling coefficients using only sampled x,y,z and the intrinsic circuit equation, with derivatives/integrals estimated numerically without graph input. This separates exact derivative tautology from an actual recovery test.
