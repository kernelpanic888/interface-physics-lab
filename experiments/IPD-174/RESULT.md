# IPD-174 — Exchange branch is unstable at the model's middle gain

The previously frozen protocol completed on all four smooth-law candidates. All 68 candidate/gain points yielded accepted exchange-periodic orbits. All 136 solver attempts are retained. Maximum full closure residual 9.23e-8 V; the largest nontrivial Floquet multiplier modulus differed by at most 0.00108 between the 128 and 256 subdivisions. The near-unit autonomous multiplier errors were at most 0.000834 and 0.000245 respectively. These are numerical checks, not interval-certified proof.

| Model | K=.06 (middle) | K=.20 | K=.25 | K=.285 (strong) |
|---|---:|---:|---:|---:|
| rate1 | 1.8726 | .4954 | .6550 | 1.8239 |
| preferred | 2.1489 | .7639 | .3851 | 1.4469 |
| rc60 | 1.9687 | .4722 | .7574 | 2.0120 |
| lowdiode | 1.9717 | .6696 | .4509 | 1.4600 |

Entries are maximum nontrivial multiplier moduli at 256 subdivisions. Below one indicates local linear stability in the modeled dyad, above one instability. At K=.06 all four exchange branches are unstable, while all four are stable at .20 and .25; at .285 all are unstable again. Fundamental phase difference is pi to within 4.0e-8 rad, second harmonic phase difference zero within 2.8e-8 rad, as expected from half-period exchange. Thus this particular exact two-node orbit cannot explain persistent stable group assignment at the model's middle gain as an attracting dyad state. Other branches, nonlinear transient behavior, heterogeneity, and network collective effects remain possible. No new measured data and no direct correspondence of effective gain to hardware parameters are established.

Reproduce with PYTHONPATH=. .venv/bin/python scripts/check_ipd174.py in a clean output directory. Input hashes, attempts, branches and all accepted monodromy eigenvalues in results/IPD-174-exchange-smooth. Next: test collective stability of a graph-compatible exchange pattern and compare its predicted stability window against the measured dip; independently verify the physical intervention in IPD-170.
