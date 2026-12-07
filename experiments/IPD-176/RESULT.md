# IPD-176 — Observed group assignments violate exact equitable coupling conditions

The additive diffusive coupling in circuit_ipd172.cpp sums y_j-y_i over adjacent j. For two distinct group trajectories y_A and y_B, the coupling on each vertex i in A is proportional to d_i,B (y_B-y_A). Identical within-group states require equal cross-group degree within that group, at times when y_A differs from y_B and coupling is nonzero, given identical intrinsic dynamics. This condition is necessary for the exact two-cluster manifold; distinct degrees can still permit approximate group structure or heterogeneous trajectories.

Using all 220 archived phase-label records (IPD-173) and the same 20 graphs as IPD-171, every gated assignment violates the equal-cross-degree condition. The degree-normalized sensitivity check also yields zero equitable assignments. No labels were selected by these scores. The measured results retain the unverified channel-to-node assumption.

| Domain/history | Window | Valid records | Gated assignments | Mean residual RMS in neighbor counts | Degree-matched permutation RMS |
|---|---:|---:|---:|---:|---:|
| Measured independent | Baseline | 39/40 | 22576 | 1.0511 | 1.1388 |
| Model ascending | Baseline | 17/18 | 7188 | 1.0065 | 1.0854 |
| Model ascending | 30th second | 16/18 | 7093 | .9998 | 1.0900 |
| Model constant | Baseline | 16/18 | 7062 | .9495 | 1.1076 |
| Model constant | 30th second | 16/18 | 7247 | .9376 | 1.0868 |

Means weight eligible records equally; the controls use eight frozen degree-stratified permutations per record. Gated samples are dependent; they are not independent trials. All 1,980 record/control rows (including invalid gates), exact fraction and cross-degree histograms are retained. Observed group assignment is closer to equitability than permutation controls in the listed aggregates, but does not meet the exact condition. Therefore IPD-174/175's equitable branch is not an appropriate exact model of the recorded phase grouping. This narrows the modeling question to non-equitable collective trajectories, approximate group synchrony and transient memory. It does not discover the physical cause of the recognition dip.

Next: directly test the effect of unequal cross-neighbor degree on the cluster trajectory. Use controlled full network integrations with matched initial states, changing only the coupling graph while keeping total edge count fixed, and compare deviations from the two-cluster solution as well as D. Physical intervention IPD-170 remains unexecuted.

Reproduce with PYTHONPATH=. .venv/bin/python scripts/check_ipd176.py in a clean output directory. All 240 input hashes and metrics retained in results/IPD-176-equitability.
