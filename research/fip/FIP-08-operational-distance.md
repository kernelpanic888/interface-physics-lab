# FIP-08 — Distinguishability derived from possible observations

Status: exact conditional mathematical theorem, exhaustive controls, restricted real-count illustration. Does not establish energy/momentum or universal reversible dynamics.
Depends on FIP-01, FIP-07.

## 1. An interface defined by tests rather than a preselected geometry

Take a state set X and a nonempty family E of observation functions e:X→[0,1] (probabilities of specified outcomes). Define
d_E(x,y)=sup_{e∈E}|e(x)-e(y)|.
This is a pseudometric by the triangle inequality; identify x~y iff d_E=0 to obtain a metric on observed classes. No Euclidean inner product, symplectic form or target conserved observable has been supplied.

If T:X→X is an allowed operation and e∘T∈E for every e∈E, then
d_E(Tx,Ty)=sup_{e∈E}|(e∘T)(x)-(e∘T)(y)|≤d_E(x,y).
The pullback family is a subset of E. This gives contraction directly from the *closure of possible future tests under allowed operation composition*. If a reverse operation S is also allowed with the same closure condition, and S∘T acts as identity on observation classes, then
d_E(x,y)=d_E(STx,STy)≤d_E(Tx,Ty)≤d_E(x,y).
Consequently distinguishability is preserved exactly. No isometry was postulated. An invertible state transformation with allowed inverse is sufficient, but hidden microstates may merge while observational classes remain reversible.

**Stability and irreversibility certificate.** If d_E(STx,x)≤δ_x and d_E(STy,y)≤δ_y, then by triangle inequality and contraction
0≤d_E(x,y)-d_E(Tx,Ty)≤δ_x+δ_y.
Loss of operational distance lower-bounds the sum of reconstruction errors of *every* allowed recovery for these two states. Perfect recovery is excluded if there is strictly positive loss, under the closure assumption. Equality for a single pair is not proof of global reversibility.

If allowed test protocols are built by words of length ≤H from basic readouts, closure is generally absent at finite H: only d_H(Tx,Ty)≤d_{H+1}(x,y) follows. An observed increase at the same finite horizon is not a contradiction.

This derivation uses independently specified protocols and closure, not a direct invariance axiom. Closure is an operational assumption about what is available, not automatically a physical property. It is the standard data-processing mechanism generalized to arbitrary bounded effects. The result is a conservation law on pairs of states under simultaneous reversible evolution, not a scalar physical charge on one state. FIP-01 rules out silently promoting it to a nonconstant invariant of a transitive reversible action.

## 2. Exact finite controls

All 256 endomorphisms of four states and all 16 binary readouts, each closed under repeated precomposition by the given map: 4096 cases and 24576 unordered pair checks. All satisfy contraction. All 384 bijection/readout cases are isometries. 624 noninjective cases with a nonconstant readout still preserve the observable distance (hidden merging). 2624 cases are nonisometric. With only the original single test, 2304 cases exhibit an apparent increase of at least one pair distance after a map. This last result explicitly rejects the substitution of an observed finite readout for a closed interface.

Retain exact witnesses:
- hidden merging T=(0,0,0,3), readout (0,0,0,1): first three states remain operationally identical and only last state is detected, so distance is unchanged;
- horizon effect T=(0,0,0,1), readout (0,1,0,0): a later test can distinguish a previously indistinguishable pair. Closing under precomposition restores the contraction bound.

Stochastic binary flip control with p' = 1/4+p/2 has exact operational contraction factor 1/2 on the two-outcome probability difference; no test by further words exceeds the original distance. All exact tests passed.

## 3. Real experimental counts: a deliberately finite interface

Reuse same no_Iz member of Zenodo 5146074, SHA-256 in FIP-07. No additional experiment, no independent replication. Four preparation labels and the common suffixes determined from available sequence labels for each gate. This is a finite lower bound on full operational distance, not a complete family. Count 39 delay values × 6 state pairs = 234 comparisons per gate, exact rational probabilities.

| gate | suffix count | increases/decreases/ties | smallest / largest change | mean change |
|---|---:|---|---|---:|
| Gi | 6 | 107/119/8 | −0.03906 / +0.04004 | −0.00103 |
| Gx | 6 | 92/71/71 | −0.03613 / +0.05273 | +0.00265 |
| Gy | 7 | 86/87/61 | −0.05469 / +0.05762 | +0.00018 |

All 3588 probability entries have ≥1024 shots. Under per-entry independent-shot binomial assumptions, a union-bound Hoeffding simultaneous radius at family α=.05 is 0.07615 for each probability and 0.30458 for a difference of two max distances (each distance has ≤2×probability error). No comparison exceeds this conservative envelope. This is not an equivalence test, and small mean changes do not prove preservation; dependence across entries does not invalidate union bound but within-entry sampling assumptions matter.

Nominal fourfold Gx or Gy roundtrip is available for all four preparations only with the empty suffix. Max deviations 0.07227 and 0.07617 from original readout; neither exceeds the analogous 2×probability envelope. Gi has no common fourfold coverage. Inverse accessibility and full-observation recovery are **not established**. One end measurement cannot show equality of all future tests.

Findings differ from FIP-07 fitted geometry diagnostics because they concern direct restricted measurements rather than a reconstructed model. Neither one demonstrates physical unitarity or its violation.

## 4. Next discriminator: time and physical charges (FIP-09)

Operational closure + reversibility yields a genuine invariant of pairs, but not the desired nontrivial physical charge. Investigate whether stronger independently available structure—continuous one-parameter time action on transition probabilities—forces a generator and conserved spectral observables. Compare classical permutation/metric countermodels, quantum projective transition probability geometry (Wigner-type reconstruction) and continuous time group conditions. Explicitly distinguish any conserved generator from measured energy in physical units; scale, time homogeneity and Hamiltonian interpretation must be independently justified. Seek data that contain independently probed dynamics over time and can predict a held-out conserved observable, rather than claiming another symmetry by definition.

## Reproduction

```sh
python3 operational_distance_audit.py > rerun.json
cmp rerun.json operational_distance_audit.json
```
Two identical runs. Original archived measurements unchanged; full pairwise readout and roundtrip records in JSON.
