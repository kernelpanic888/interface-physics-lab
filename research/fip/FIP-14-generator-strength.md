# FIP-14 — Estimate interaction strength from inferred structure

Status: retrospective out-of-fit repeated-operation forecast and quantitative algebra theorem. No new fundamental law established.
Depends on FIP-12/13.

## 1. Dynamic prediction from the inferred axis

FIP-13's estimated double-commutant directions (not the known ideal Pauli axis) define normalized traceless Hermitian matrices H. Fit a single signed angle θ to the one-step measurement table only:
Uθ=exp(−i θH/2), transfer Rθ on Pauli coefficients. An alternative additionally fits a scalar depolarizing gain g∈[0,1] on all nonidentity coordinates. Repetitions use nθ and g^n. Predictions in measured table coordinates are M D(g^n) R(nθ) M^-1 B0. Two calibration assumptions: M=I (nominal readout), M=B0 S0^-1 (nominal preparations). Neither certified true. All fitting choices fixed in FIP-14-protocol.md. No known θ or gate name used in fitting (labels identify repetitions); ideal known angle .5 and nominal Pauli generator used only as baseline. Source data unchanged: https://doi.org/10.5281/zenodo.18759706 (Liu et al., https://arxiv.org/abs/2507.07912). The 3/5 tables were seen in earlier reports; hence this is retrospective out-of-fit, not a new blinded experiment.

| Family / gauge | θ unitary | θ with depolarization | gain | 3/5 RMSE (depol) |
|---|---:|---:|---:|---|
| RZX / readout | .53126 | .53126 | .99201 | .0366/.0459 |
| RZX / preparation | .54055 | .54043 | .99423 | .0436/.0534 |
| RZZ / readout | .55095 | .55095 | .96723 | .0528/.0733 |
| RZZ / preparation | .55271 | .55227 | .96699 | .0539/.0694 |

The two-parameter depolarizing candidate beats the original unconstrained 16×16 one-step power prediction and the nominal .5 angle in **all eight** gauge/repetition comparisons. Not eight independent experimental replications: two physical families × two gauges × two repetition counts. Both inferred directions and angle/gain fitted only to B1. Nominal readout RZX 5-repeat RMSE .0459 vs nominal .0692 and unconstrained .0934; RZZ .0733 vs .1043 and .1063. Two out-of-range entries occurred across nominal-preparation pure-unitary predictions; none for depolarizing candidates. No clipping. Depolarizing is a descriptive noise model and not proof of actual isotropic dissipation; residuals remain and calibration dependence is present. θ is per gate application, not frequency per second, and nonunique phase branches/possible alternative models remain (FIP-09). The inferred approximate interaction axes generated useful restricted dynamical predictions; the known overrotation on RZX was also reported by the source authors, so not a new phenomenon.

## 2. Quantitative approximate algebra closure

Assume a unital CP Heisenberg map Φ and faithful invariant density ρ with λ=λ_min(ρ)>0. For Hermitian A,B, ε_A=||Φ(A)-A||∞ and ε_B analogously. Kadison-Schwarz defect D_A=Φ(A²)-Φ(A)²≥0 and invariant trace give
Trρ D_A = Trρ(A²−Φ(A)²) ≤ 2||A||∞ ε_A.
Here unital positive maps contract the Hermitian operator norm. Since ρ≥λI and D_A≥0, λ||D_A||∞≤Trρ D_A, hence ||D_A||∞≤2||A||∞ ε_A/λ.

Stinespring Φ(X)=V†π(X)V gives covariance
Φ(AB)−Φ(A)Φ(B)=V†π(A)(I−VV†)π(B)V.
For Hermitian A,B its operator norm is ≤sqrt(||D_A||∞ ||D_B||∞) by factorization and submultiplicativity. Splitting the product of Φ(A),Φ(B) minus AB yields the explicit bound
```
||Φ(AB)−AB||∞ ≤ 2 sqrt(||A||∞ ||B||∞ ε_A ε_B)/λ
                    + ||B||∞ ε_A + ||A||∞ ε_B .
```
The same bound applies to Jordan and commutator combinations after triangle inequality. For zero errors it recovers FIP-13. It does **not** follow merely from small singular values in a tomography table; CP, unitality, invariant state and quantitative faithfulness are independently required.

600 numerical controls, dimensions 2,4,8: channels are mixtures of a unitary commuting with a known faithful ρ and a reset expectation Trρ(A)I; random normalized Hermitian A,B. All covariance and product bounds passed; max observed ratio error/bound .38002. This verifies implementation, not the theorem's proof.

The dependence on λ is essential. Exact three-state stochastic matrix
Kδ = [[1−δ,δ,0],[1/2,0,1/2],[0,δ,1−δ]]
with 0<δ≤.1 has faithful stationary weights (1,2δ,1)/(2(1+δ)). The observation h=(0,1/2,1) has one-step defect δ/2 while its square has defect exactly 1/4. As δ→0, the former tends to 0 without product closure, even though every δ>0 has a faithful state. Seven rational δ=10^-1…10^-7 checked exactly. Thus an empirically tiny drift of single observations cannot establish approximate conserved algebra without quantitative control of accessible state weights.

## 3. Broadening back to classical physical interfaces

The quantum case supplies a strong inverse path: conditional observable structure → approximate commutant → inferred axis → scalar strength from one-step operation → repeated predictions. It still relies on Pauli state and intervention algebra, and a specific candidate dimension, not a universal interface theory.

Return next to a different, classical physical domain. Located independently measured two-cart interaction experiment, "Time resolved investigations of momentum, energy and work during an elastic collision", https://doi.org/10.1088/1361-6552/adeb2b . Original accessible PDF saved under sources/collision2025/article.pdf, SHA256 53e4537b3f6f858c3f7031c1f312a0891fcf5bd5f8ec7c4acd33099519b2d420. Paper states source data in article/supplements, no raw table identified yet; plots not numerically inspected. FIP-15: derive local oriented interface-transfer conservation from graph incidence and independent reciprocal transfer measurements, then compare integrated force sensor signals against independently measured velocity/momentum time traces in that experiment if identifiable. Do not infer forces from the same velocity data and present as independent test. If only figures available label digitization and uncertainty, and do not infer universal mechanics from one collision. Link local conservation to many-interface composition and cycle ambiguity; seek concrete conditions giving new predictions across domains. Original global objective remains active.

## Reproduction
```sh
OPENBLAS_NUM_THREADS=1 work-pechal-venv/bin/python generator_angle_audit.py > rerun.json
cmp rerun.json generator_angle_audit.json
python faithful_closure_audit.py > closure-rerun.json
cmp closure-rerun.json faithful_closure_audit.json
```
Two byte-identical runs for each receipt.
