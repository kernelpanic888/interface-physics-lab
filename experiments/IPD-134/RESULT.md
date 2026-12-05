# IPD-134 — Ensemble step refinement
Protocol aef4adf. 2,016 simulations, all complete and raw hashes/size verified; six initial states, four step sizes. Group means at 64 steps:

| Network | Index | Measured half / half occupancy / parity | Nominal ensemble half / half occupancy / parity | 32→64 max mean change |
|---|---:|---|---|---:|
|R1|5|-.1326 / .1224 / .0063|.0413 / -.0364 / -.0005|.0110|
|R1|20|-.4053 / .4000 / .2221|-.0240 / .0420 / -.0471|.0109|
|R1|95|-.0054 / .0000 / .0011|.9451 / -1 / -1|<.0001|
|R11|5|-.0463 / .0449 / .0244|.0641 / -.0621 / -.0062|.0199|
|R11|20|-.3215 / .3163 / .1812|-.0726 / .0709 / -.0172|.0299|
|R11|95|.4179 / -.4286 / -.4286|.9437 / -1 / -1|<.0001|

All six groups meet frozen <=.05 aggregate step-refinement criterion. This does not establish trajectory convergence, representativity of initial states or correctness of the numerical model. Middle and strong discrepancies remain at finest tested step. Next: evaluate source-documented acquisition filtering explicitly in forced drive/output using candidate regularized inverses and matched forward filtering, retaining IPD-85 negative inverse calibration as limitation. Test on R1/R11 with fixed settings and 64 substeps; no choice based on middle results.
