# IPD-175 — Equitable network replication does not stabilize the middle-gain orbit

For a balanced regular bipartite graph, equal total incoming coupling K and equal cluster states make the IPD-174 dyad orbit an exact network solution. Linear perturbations decompose along singular vectors of the normalized interpartition adjacency. Diagonal coupling damping stays fixed and the off-diagonal coupling in each six-dimensional block is scaled by its singular value. The singular value 1 is the original quotient dynamics. Consequently a quotient instability cannot be removed by transverse modes in this exact equitable construction.

Computed 680 tangent blocks at two subdivisions and 340 full-network model/gain/graph combinations, across K2,2, C6, C8, cube Q3 and K3,3. The eta=1 spectra reproduce IPD-174 within 1e-8. Maximum difference between full network maximum moduli at the two resolutions is .001073.

| Gain K | Locally stable network combinations | Range of max nontrivial modulus |
|---:|---:|---:|
| .06 | 0/20 | 1.8726–2.1489 |
| .20 | 20/20 | .6716–.8916 |
| .25 | 20/20 | .5997–.8646 |
| .285 | 0/20 | 1.4469–2.0120 |

Graph replication preserves the instability of the middle and strong branches in all tested regular bipartite graphs. At the two other gains the transverse modes do not destroy local stability. This is a controlled model result, not proof that physical networks cannot organize into subharmonic groups. Real graphs may have unequal coupling degrees, non-bipartite edges, heterogeneous components, or a different collective state. In particular the observed finite-time memory at middle gain in IPD-173 cannot be attributed to attraction to this exact equitable exchange orbit.

Next discriminating check: measure how far recorded model group assignments depart from the equal cross-group coupling needed for exact cluster dynamics, and test full-network trajectories under heterogeneous cross-group coupling. Independently the real-hardware protocol IPD-170 remains unexecuted.

Reproduce with PYTHONPATH=. .venv/bin/python scripts/check_ipd175.py in a clean result directory. Full spectra and network scores are retained; input hashes in blocks.json. No new empirical measurements.
