# FIP-02 — Which interface information is sufficient for momentum?

Status: exact conditional mathematical result; positive and negative synthetic controls. No empirical claim, no new physical law claimed.
Depends on FIP-01; no oscillator analysis resumed.

## 1. Observable interface

Two particles with masses m1=2, m2=3 on a line. Define Q as the center-of-mass position, r=x1-x2, P=p1+p2, p=(m2*p1-m1*p2)/(m1+m2). These are canonical coordinates (Q,r,P,p). The minimal relative interface reads (r,p), not (Q,P).

The closed Hamiltonian positive control is H=P²/(2M)+p²/(2μ)+k*r²/2, M=5, μ=6/5, k=3/2. Use kick then drift with h=1/10:
- p' = p-h*k*r; r'=r+h*p'/μ
- P' = s*P+b; Q'=Q+h*P'/M

Baseline s=1,b=0. Compare a common momentum kick s=1,b=1/5 and common-mode drag s=9/10,b=0. Their relative interfaces evolve identically for every initial relative state, for arbitrarily many steps. The hidden P may stay fixed, drift or decay. These are model controls, not sampled measurements.

## 2. Three different properties

On the canonical phase space, the translation action is τ_a(Q,r,P,p)=(Q+a,r,P,p); reflection is R=-Id. For a map F:
- translation equivariance Fτ_a=τ_aF;
- reflection equivariance FR=RF;
- symplecticity F*ω=ω, with ω=dQ∧dP+dr∧dp.

They can be tested as separate structural hypotheses: common spatial displacement, physical reversal of all spatial positions and momenta, and preservation of signed canonical areas under perturbations. A static relative-position interface does not imply any of them for the physical evolution. In particular, ω is extra structure, not an observable that follows from FIP-01 equivalence.

## 3. Derivation of momentum conservation without imposing it

**Theorem.** Let F be a smooth symplectic evolution map on a connected, translation- and reflection-invariant canonical phase space. Assume it commutes with all translations τ_a and reflection R. Then P∘F=P.

Proof. Differentiate equivariance in a at zero, obtaining DF e_Q=e_Q. For every tangent vector v, symplecticity gives
ω(e_Q, DF v)=ω(DF e_Q,DF v)=ω(e_Q,v).
Since ω(e_Q,v)=dP(v), this is d(P∘F)=dP. Thus Δ=P∘F-P is constant on the connected domain. Because P(Rz)=-P(z) and FR=RF, Δ(Rz)=-Δ(z); constancy forces Δ=0. QED.

More generally in spatial dimension d, translation equivariance and symplecticity imply constant vector drift c∈R^d. Equivariance under any spatial symmetry group whose common fixed vector subspace is {0} forces c=0. E.g. all spatial rotations in d≥2 suffice. This theorem derives the conserved momentum from the stated structures, without requiring H be exactly translation invariant or requiring the target P equality in the admissibility rule. It uses canonical symplectic geometry; that is a nontrivial external assumption, not yet derived from TMI. The result belongs to standard symplectic momentum-map reasoning; novelty not claimed.

The usual Noether route (translation invariance of the action for a variational system) supplies a positive physical control; translation equivariance of equations is strictly weaker. A uniform force is an explicit counterexample even if dynamics remains Hamiltonian. See David Tong, Classical Dynamics, section 2: https://www.damtp.cam.ac.uk/user/tong/dynamics/dynhtml/S2.html ; boundary-term distinction: https://arxiv.org/abs/1711.10390 (abstract consulted via search).

## 4. Independent exact arithmetic experiment

Run:
```sh
python3 two_body_symmetry_audit.py > rerun.json
cmp rerun.json two_body_symmetry_audit.json
```

All 31 recorded relative states (initial + 30 steps) were byte-exact rational matches in the three models.

| Case | Translation equivariance | Reflection equivariance | Symplectic | P initially→finally |
|---|---|---|---|---|
| isolated | yes | yes | yes | 1→1 |
| common kick | yes | no | yes | 1→7 |
| common drag | yes | yes | no | 1→(9/10)^30≈0.04239 |

An independent enumeration of every 4×4 integer matrix with fixed translation column and all remaining coefficients in {-1,0,1} covered 531441 matrices. 444 were symplectic (canonical column pairing test). Each of those linear maps preserved P. For each, all 81 affine biases were considered: 23976 cases were symplectic translation-equivariant affine maps with nonzero P drift; imposing reflection eliminated all of them (444 maps left). Two identical runs completed; JSON receipt retained. The enumeration is a bounded check, not the proof.

## 5. Operational implication and remaining gap

Relative recordings alone cannot discriminate the three controls, even without noise or finite sampling. In addition to relative observables, independently access absolute position and mechanical momentum under controlled perturbations. Test common-shift equivariance, reflection equivariance, and the canonical Jacobian condition using separate trajectories. Only then predict absence of global momentum drift in a held-out trajectory; do not impose conservation in a fitted map.

A new discriminating question is whether approximate structural preservation quantitatively bounds momentum drift. Derive a stability inequality for a bounded connected domain where translation generator and ω have a calibrated scale. Use synthetic nonlinear controls and numerical differentiation to separate structural defects from measurement error, and then choose a real physical system with independent coordinate/force calibration. Finite samples cannot prove the global hypotheses; systematic deviations must remain visible.

FIP-03 will investigate this bound before any new physical-law claim. The fundamental TMI goal remains open: we have not derived symplecticity, physical admissibility, inertial structure or new physical predictions from the interface alone.
