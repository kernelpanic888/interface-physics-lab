# FIP-01 — Does distinguishability alone imply conservation?

Status: mathematical negative result, proof and exhaustive finite control; no physical law established.
Scope: the proposed Fundamental Interface Principle (TMI), not the paused oscillator-mechanism investigation.

## Independent input and target

Let X be a nonempty finite state space. The observational interface is specified by an equivalence relation E (same reading). No conserved quantity or dynamics is included in E. Consider the maximally permissive candidate family M(E) of maps T:X→X such that E(x,y) iff E(Tx,Ty). A universal invariant Q must obey Q(Tx)=Q(x) for all T in that family.

## The obstruction — exact theorem

For any x,y, let A=[x] and B=[y]. If A=B, a map replacing the entire class A by y, and acting identically elsewhere, belongs to M(E) and sends x to y. If A≠B, map every member of A to y and every member of B to x, leaving other classes untouched. This exchanges two class labels without merging or splitting any classes, hence belongs to M(E), and sends x to y.

Thus M(E) acts transitively (as a monoid); Q must be constant. In particular preservation of the equivalence structure **does not imply a nontrivial universal conservation law**. The argument does not need finite X, as the maps above use only x and y and their classes.

If we require reversibility (bijections of X), the exact finite obstruction changes: an E-preserving bijection sends classes bijectively to classes of equal size. Conversely any two equally sized classes admit a bijection exchanging them, with arbitrary permutations within each class. Orbits of all these bijections are precisely sets of states in classes of equal cardinality. Consequently every universal invariant is a function of class size, and every such function is invariant. Class size may itself be unavailable experimentally, especially with hidden microstates. It is not a physical conservation law without a physical interpretation.

## Independent exhaustive control

Run:
```sh
python3 finite_interface_audit.py > rerun.json
cmp rerun.json finite_interface_audit.json
```
For n=1,…,5 the implementation exhausts 75 distinct equivalence relations, 166,484 partition/map pairs and 6,635 partition/bijection pairs. Checks exact quotient permutation coverage, group size formula, transitivity of unrestricted maps, and orbit equivalence characterized by class cardinalities for bijections. Two runs were byte-identical; assertions passed.

## Equivariance is not conservation

The states 0,1,2,3 have class labels Q=(0,0,1,1).
A symmetry G=(1,0,3,2) preserves Q. Evolution F=(2,3,0,1) commutes with G yet changes Q on every state. Both maps preserve E in both directions.
This separates symmetry of dynamics (commutation) from invariance along the dynamics (Q∘F=Q). Even knowing a symmetry group does not permit an arbitrary conserved physical observable to be inferred. Noether requires a suitable dynamical variational structure and action symmetry.

## Implication for TMI

The original global goal stays intact. Bare indistinguishability is insufficient. We must seek a physically motivated richer interface (independently measured relations, geometry, composition or access constraints) plus a dynamical admissibility principle, with demonstrable consequences that were not assumed. Do not repair the counterexample merely by declaring that the desired Q must be preserved.

## Next discriminating test (FIP-02)

Use a minimal two-body model: independently specify a measured relative configuration interface, compare the families of all maps preserving its geometry versus local Hamiltonian dynamics derived from a translation-invariant interaction. Check whether total momentum is forced only after adding the variational/symplectic conditions and construct an equivariant non-Hamiltonian countermodel. Then seek an independently constrained additional structure that distinguishes the two families and yields a falsifiable physical prediction. Known momentum conservation is a positive control, not evidence for a novel physical principle.

## Existing TLFL context

Inspected local /Users/panic/tmi, HEAD 8ed1362 (working tree has unrelated edits, left untouched). Existing TwoSidedInterface describes separation, boundaries and directed contact; it is not an equivalence-relation model. Existing research/invariant-transport-closure-v0.1 explicitly assumes a named transition and invariant return. Neither is evidence that conservation follows independently from distinguishability. This note is a candidate mathematical contract, not a replacement of the established library or a Lean-verified theorem.
