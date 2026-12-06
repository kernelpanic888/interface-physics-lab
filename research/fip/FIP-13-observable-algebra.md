# FIP-13 — Reconstructing a candidate interaction generator from conserved-observable structure

Status: exact conditional algebra result and retrospective experimental identification of two known designed generators. Not discovery of a new interaction or physical law. Depends on FIP-12.

## 1. Why conserved observables might form an algebra

For unitary dynamics Φ(A)=U†AU, the fixed operators are exactly the commutant of U. It is closed under sums, adjoint and products. For a true nontrivial Pauli rotation U=cos(θ/2)I−i sin(θ/2)P with P a traceless two-qubit Pauli, the fixed space is commutant of P if sin(θ/2)≠0. The ±1 eigenspaces each have dimension 2; the commutant is M₂⊕M₂, dimension 8 over C, and its commutant is span{I,P}. Thus the full fixed algebra determines the generator direction up to affine spectral parameters, not its sign, speed, or discrete-time aliases. In general double commutant recovers spectral algebra, not a unique Hamiltonian.

There is a stronger sufficient condition not requiring a unitary dynamics. Let Φ be a unital completely positive map in Heisenberg picture and let ρ be a faithful invariant density for its adjoint, TrρΦ(X)=TrρX. If A=A† is fixed, Schwarz inequality gives D_A=Φ(A²)−Φ(A)²≥0, and TrρD_A=0. Faithfulness implies D_A=0. In a unital CP Stinespring representation Φ(X)=V†π(X)V, this equality implies (I−VV†)π(A)V=0. Consequently Φ(AB)=Φ(A)Φ(B) and Φ(BA)=Φ(B)Φ(A) for any B. Decompose general fixed operators into real/imaginary Hermitian parts: the fixed space is a *-algebra. This is an established multiplicative-domain argument, not a new physical law.

Without faithfulness, even a unital CP map need not have a fixed space closed under ordinary product. Explicit diagonal/classical control K=[[1,0,0],[1/2,0,1/2],[0,0,1]], with middle state transient. h=(0,1/2,1) is fixed but h² is not; invariant probabilities vanish on middle state. It can be realized as a commutative unital positive map (hence CP). Thus the proposed closure principle requires more than merely finding fixed observations.

## 2. Independent generator ranking from the observed fixed space

Use only one-step RZX and RZZ q3q5 matrices from source Liu et al. https://arxiv.org/abs/2507.07912 , archived data https://doi.org/10.5281/zenodo.18759706. Frozen retrospective FIP-13-protocol.md. The paper specifies RZX(θ)=exp(−iθ Z⊗X/2), RZZ analogously. These are the reference answers; they were not used when ranking generators. The known designed two-eigenspace class supplies candidate dimension 8; no claim of blind dimension discovery.

Find 7 least-changing traceless observed directions from SVD of (B1−B0)ᵀ, add identity, orthonormalize in nominal normalized Pauli coordinates. Evaluate algebra product closure: for each pair of normalized Hermitian basis members A,B, project (AB+BA)/2 and (AB−BA)/(2i) onto learned subspace and compute RMS norm of residual in normalized trace/4 coefficient metric. Exact algebra gives 0. Compare same-dimension controls from 7 most-changing directions and 128 deterministic random subspaces, all containing I. Rank every possible 15 nonidentity Pauli generator by normalized projector overlap with its exact commutant; independently calculate a minimum-singular-vector approximate double commutant in the full 15-dimensional traceless Hermitian space.

15 ideal Pauli-generator cases checked exactly to floating precision; both closure and blind generator recovery pass, and the nonfaithful classical counterexample verified. No channel constrained to respect the target generator.

## 3. Positive physical-data result and negative exact-closure result

| family | learned Jordan/Lie residual | closest Pauli commutant | overlap | dominant coefficient of approximate double commutant |
|---|---|---|---:|---:|
| RZX | .09190/.09231 | ZX (rank 1 of 15) | .99262 | ZX .99840 |
| RZZ | .15226/.15738 | ZZ (rank 1 of 15) | .97509 | ZZ .99295 |

Next-best overlap ~.504 for RZX/.507 for RZZ, far smaller. Approximate double-commutant smallest singular values .215 and .380, next values 1.922 and 1.805. Thus neither numerical commutant is exact; we do not assert any exact nontrivial fixed algebra. Both product residuals outperform every random subspace (median .39290/.47984); most-changing controls have .532/.609 and .518/.598, respectively. Gap between estimated 8th and 9th singular values exists in both, but rank still hypothesis class. The operationally estimated almost-invariant space permits correctly identifying the dominant known interaction axis. This is a useful inverse inference from responses rather than putting the axis into the fit.

Transferred measured coefficients to an alternative gauge assuming ideal nominal preparations: M=B0 S0^-1 and w_phys=Mᵀw. The two candidate labels remain first and overlaps .98931/.97598, product residual .10425/.10256 and .15453/.15457. 64 random small (entry SD .08) invertible coordinate perturbations per subspace retain the respective top label in all 64/64 each; closure residual worsens. These perturbations are hypothetical numerical sensitivity, not a calibrated uncertainty distribution. Larger arbitrary similarity changes need not preserve the Pauli product; actual SPAM calibration still required.

## 4. Retrospective repeated-data check

Whole 8-dimensional selected-subspace drift (including identity; metric normalized over all basis directions and 16 preparations):
- RZX 1/3/5 repeats: .00976 / .03687 / .06196;
- RZZ 1/3/5: .01918 / .06681 / .10097.
Both grow. Neither complete subspace is exactly invariant; source's independently designed ideal labels do not certify perfect physical operation. The source same device and repeated counts already inspected in FIP-12 are not new blinded data.

## 5. Next discriminating step

FIP-14: use the independently inferred approximate double-commutant direction to fit a candidate rate/angle from one-step data, fit no conservation target, and compare later repeat forecasts with the unconstrained FIP-12 transfer and known nominal ideal gate. Check contraction/noise alternatives and gauge sensitivity; candidate generator direction recovered but phase/sign/rate not determined by its commutant alone. For a unital CP map with a faithful invariant state, derive quantitative approximate product closure from small fixed-point defects and a bound on inverse faithfulness, then demonstrate why near-fixed observations do not guarantee this without independent calibration. Ultimately need a new physical setting and independently calibrated generator to test a *new* predicted conserved quantity rather than only recover known designed gate axes. Fundamental TMI objective remains open.

## Reproduction
```sh
python commutant_audit.py > rerun.json
cmp rerun.json commutant_audit.json
```
Two byte-identical runs. Normalized operator metric and all coefficients/singular values/perturbations summary retained in JSON.
