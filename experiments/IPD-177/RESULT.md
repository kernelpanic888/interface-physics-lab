# IPD-177 — Unequal cross-degree breaks the exact orbit and changes observation

All 96 integrations completed, with four model candidates, three total-gain labels, two perturbation seeds, two matched 42-edge graphs and two integration resolutions. The first import attempt was interrupted while Matplotlib queried system fonts; no integrations had started. Reusing a writable copy of the existing font cache resolved it. Input files, trace hashes and all scores retained. Raw traces remain in data/raw/ipd177; the experiment is synthetic.

The regular graph has degree 3 at each vertex. The heterogeneous graph keeps its connected 28-cycle and relocates the additional 14 cross-group edges. Intrinsic model, initial state, number of edges and per-edge coupling K/3 are matched. Per-vertex coupling is therefore unequal in the heterogeneous graph intentionally.

| K | Graph | Late within-initial-group RMS, V (32) | D AUC (16) | D AUC (32) |
|---:|---|---:|---:|---:|
| .06 | regular | .38076 | .61608 | .65334 |
| .06 | heterogeneous | .44543 | .56941 | .57896 |
| .20 | regular | near zero | .22917 | .22917 |
| .20 | heterogeneous | .27323 | .48092 | .51927 |
| .285 | regular | .37361 | .76909 | .70351 |
| .285 | heterogeneous | .30769 | .66010 | .64117 |

Eight model/seed runs per cell, equal-run mean. The regular .20 cluster remains nearly exact, consistent with the linear stability result. In the unequal-degree graph the initial groups spread even at .20. At .06 the unequal-degree graph also has larger within-group spread and lower mean D at both resolutions. At .285 the direction of the spread effect reverses. Middle D is below strong in 7/8 and 5/8 regular runs (16/32 subdivisions) and 6/8 and 7/8 heterogeneous runs. These contrasts are descriptive; the long trajectories can be sensitive to numerical perturbations and individual AUC scores are not resolution invariant. The near-exact regular .20 case has highly degenerate predictor columns; its AUC is not a direct measure of physical connectivity. The three settings do not establish an entire weak–middle–strong dip.

This controlled change supports a role for unequal interaction counts in the model's collective trajectories and edge ranking, but it simultaneously changes the graph and the sum of coupling on individual nodes. The factor does not explain the original measured dip uniquely. Next: separate degree variation from effective total coupling via a degree-normalized control on the same heterogeneous graph, and compare independently acquired external datasets via the existing fixed D estimator. The physical IPD-170 intervention is still not executed.

Reproduce with PYTHONPATH=. OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/check_ipd177.py in clean output directories. See the protocol and metrics.csv, graphs, initial state files and source hashes. Retain the original pulse/phase history reports.
