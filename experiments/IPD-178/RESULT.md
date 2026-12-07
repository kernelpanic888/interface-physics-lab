# IPD-178 — Equalizing incoming gain restores the exact cluster at K=.20

All 96 runs completed. All 48 regular-graph traces have identical SHA256 hashes to their IPD-177 counterparts, establishing the arithmetic control. The heterogeneous adjacency and initial-state files were verified identical to IPD-177 before integration. Degree normalization replaces each receiver's edge coefficient K/3 with K/d_i, yielding the exact cluster manifold on this wholly bipartite graph.

| K | Raw late group RMS V (32) | Normalized RMS V (32) | Raw D (16/32) | Normalized D (16/32) |
|---:|---:|---:|---:|---:|
| .06 | .44543 | .32652 | .56941/.57896 | .55452/.61411 |
| .20 | .27323 | near zero | .48092/.51927 | .22473/.22744 |
| .285 | .30769 | .33507 | .66010/.64117 | .69374/.69688 |

Each cell averages eight candidate/seed runs. Normalization restores near-exact within-group synchrony at .20 and sharply reduces distinguishability of individual graph edges. At .06 normalization reduces spread at both resolutions, but the mean D change reverses between them. At .285 mean D increases. Thus unequal total coupling explains much of the loss of cluster equivalence at .20 in this model; its effect on the middle D is not resolution-robust. Strong-gain results cannot be extrapolated to the physical apparatus. Exact-synchrony columns can be rank-degenerate, so the .20 AUC is a descriptive score, not evidence that the physical connectivity disappears.

The normalization creates unequal directional weights, unlike an equal reciprocal per-edge physical coupling law. It is a controlled numerical intervention, and no hardware data were acquired. The original measured midrange recognition loss still has multiple candidate mechanisms.

Next: a direct prediction of recognizability across the gain range using independently controlled response/synchrony metrics, including a weak anchor. Search for independent physical datasets with verified topology and coupling sweep; the model alone cannot decide the real circuit mechanism.

Reproduce with MPLCONFIGDIR set to a writable existing font cache, OPENBLAS_NUM_THREADS=1 PYTHONPATH=. .venv/bin/python scripts/check_ipd178.py in clean output directories. All source hashes, inputs, states and scores retained in results/IPD-178-normalized; raw simulated traces in data/raw/ipd178.
