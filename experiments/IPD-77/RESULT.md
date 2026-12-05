# IPD-77 — A y-only physical relation recovers links in the simulated middle regime

Mean D and coefficient error for the nine-sample derivative stencil. The proxy gate uses only y and intrinsic parameters.

| K | All-row D | Oracle-gate D | Proxy-gate D | Proxy coefficient error |
|---:|---:|---:|---:|---:|
| .05 | .59546 | 1 | 1 | .05385 |
| .10 | .46604 | 1 | 1 | .09764 |
| .50 | .46430 | 1 | .97889 | .49235 |
| 1 | .51807 | .94600 | .85489 | 6.06735 |

The proxy gate restores perfect mean D at .05 and .10 with both derivative stencils; roughly 76% of training rows are included at these anchors with the nine-sample choice. The unfiltered relation performs poorly because the nonlinear forcing term is omitted. The stronger coupling produces much larger coefficient errors even with useful rankings. This is a model-matched simulated result and the gate ignores coupling in its proxy for x. It does not establish the experimental mechanism or validity of the nominal parameters for measured voltages.

All 80 full-state input hashes verified; all fitted coefficient matrices and ranks retained. Next apply the frozen y-only proxy and all-row controls to real R11–R20 measurements at three anchors, with no parameter fitting, and assess sensitivity to derivative noise and nominal parameter mismatch.
