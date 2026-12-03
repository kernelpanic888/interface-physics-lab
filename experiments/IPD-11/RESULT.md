# IPD-11 — Why does the recognition score dip?

On the existing R11–R14 recordings, the explanation that held across all four networks is that pairs listed as direct connections lose relative rank in the middle band. This is a property of the score comparison, conditional on the assumed channel ordering. The physical cause of the rank change remains open.

| Check | Result |
| --- | --- |
| Direct-connection ranks | Negative contribution in all eight network-by-reference comparisons (−0.13397 to −0.29644 D). |
| Alternative-pair ranks | Negative in all four comparisons with weak coupling and in one of four comparisons with strong coupling. |
| Linear five-node filter control | Zero valleys in each of six filter-by-ridge settings, each with twelve seeds. The tested filters were insufficient in this model. |
| Nonlinear model with an explicit sign change | Zero to eight valleys per twelve seeds across settings. No setting met the declared nine-of-twelve rule. This model is an unverified sensitivity variant. |
| Literal published circuit equations | All 132 seed-by-coupling attempts hit the escape guard. Their valley outcomes are unavailable. |

The pair analysis uses two-factor rank swaps, averaging both orders and each of the nine matched middle/reference index combinations. It preserves the original D contrast but does not establish a causal ordering between the two rank distributions. The sign variant keeps the published coefficients except for the explicit sign change described in the addendum. The original source-model integration failure and the mismatch between partial numerical trajectories are retained in the logs. Independent solvers agreed on escape in the tested preflight case. The bounded sign variant passed its short integration check.

The filtering comparison applies the specified 1.5 kHz cutoff and 30 kHz sampling rate with three implementations, including an unfiltered comparator. The physical filter implementation and channel-to-node ordering remain unverified. All physical comparisons use previously examined R11–R14 from the same apparatus. The analysis does not extend to R15+.

See the protocol and its addendum for the declared criteria. Machine-readable contrasts, score matrices, trajectory archives, failed attempts, and verification manifest are under `results/IPD-11-20261203`. The prior Zenodo v0.13.0 archive covers IPD-10.
