# IPD-107 — Exact symmetric dyad lifting is excluded on all twenty graphs

For two identical node states with labels s_i in {−1,+1}, same-group coupling contributes zero and the opposite-group degree multiplies the dyad coupling. The symmetric exchange orbit with nonzero coupling requires equal constant positive cross-degree d at every vertex. All twenty graphs are connected and have leaves, so d=1 is necessary. This implies Ls=2s, and hence eigenvalue 2 of L is necessary.

All twenty Laplacians lack eigenvalue 2. This was checked numerically, by binary feasibility with HiGHS (all infeasible), and additionally by exact integer Bareiss determinants of L−2I (all nonzero). The result algebraically excludes exact lifting of the two-state symmetric dyad at any nonzero common K on these graphs. It says nothing about arbitrary nonidentical or multicluster periodic orbits.

For observed middle group assignments the mean cross-degree is 1.85357, mean within-record SD 1.05576; 6.34% of nodes have zero opposite-group neighbors on average. No observed or random group assignment satisfies the exact lift condition. All graph/label hashes and node counts retained.

Next use the proven mismatch to test a less restrictive nonlinear mechanism: whether the actual middle-phase group arrangement has unusually high cross-degree after controlling group size and vertex degree, and whether group opposition persists more strongly on particular local motifs. This remains an observational hypothesis; the nominal dyad cannot be asserted as the physical mechanism of the measured network.
