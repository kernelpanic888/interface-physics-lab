# IPD-96 — Measured middle half-frequency energy shifts toward high graph modes

Mean unit-phasor graph spectral measures.

| Dataset | Band | Anchor | Zero mode | Highest seven modes | Normalized Laplacian energy |
|---|---|---|---:|---:|---:|
| Measured | Half | Weak | .03111 | .26581 | 1.03739 |
| Measured | Half | Middle | .01418 | .31542 | 1.17367 |
| Measured | Half | Strong | .09942 | .05385 | .43172 |
| Measured | Core | Weak | .09486 | .13596 | .73276 |
| Measured | Core | Middle | .69716 | .00891 | .12185 |
| Measured | Core | Strong | .97093 | .00125 | .01209 |
| Homogeneous simulation | Half | Weak | .03813 | .23882 | .97431 |
| Homogeneous simulation | Half | Middle | .12790 | .06670 | .55962 |
| Homogeneous simulation | Half | Strong | .54836 | .01253 | .11390 |
| Heterogeneous simulation | Half | Weak | .03919 | .24234 | .98069 |
| Heterogeneous simulation | Half | Middle | .12812 | .06557 | .55670 |
| Heterogeneous simulation | Half | Strong | .59683 | .00993 | .09688 |

The real half-frequency component is unusually rough on the known graph at the middle anchor while the core becomes spatially smooth. The nominal simulations instead smooth the half component with increasing K. Channel-normalized analytic voltage gives the same qualitative result. These are descriptive graph projections and inherit the unverified mapping. Unlike a phase-only interaction fit, they directly quantify observed spatial structure, but do not identify the circuit mechanism generating it.

Verified Parseval and Laplacian quadratic identities for all 1,200 metric rows; 33,600 mode-energy rows retained. Next split the real matched half residual into the highest graph-mode subspace and its complement; compare equal-energy additions to the core and fixed random rank-matched subspaces. This tests whether the high graph modes contribute disproportionately to the middle-estimator penalty.
