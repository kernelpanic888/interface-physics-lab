# IPD-76 — Sampled full-state dynamics recover the simulated edges

Mean across ten configurations, fit without the graph and score afterward.

| K | Centered second-order D | Centered fourth-order D | Simpson integral D | Simpson coefficient error | Simpson held-out flux-target error |
|---:|---:|---:|---:|---:|---:|
| .05 | 1 | 1 | 1 | .000521 | .035222 |
| .10 | 1 | 1 | 1 | .000526 | .024780 |
| .50 | .995597 | 1 | 1 | .001913 | .019537 |
| 1 | .814751 | .958438 | .998713 | .117622 | .045267 |

The full-state physical regression has no middle dip for any of the three numerical methods. The integral method nearly recovers coefficients at the first three anchors. Strong synchronization degrades coefficient recovery even with high rank scores. The full-state inputs are simulated and the intrinsic equation is known exactly; real measurements contain only y. This demonstrates that the dip can arise when an estimator ignores intrinsic dynamics, even with a physically present connection.

All 80 full-state input hashes verified. The entire coefficient matrices, singular values and rank vectors are retained. Next derive an observation-only relation by eliminating the unobserved x voltage from the equations, and test whether intervals where the nonlinear branch is inactive permit dynamical reconstruction using only y. Evaluate graph-blind fits and quantify the numerical and branch-selection limitations.
