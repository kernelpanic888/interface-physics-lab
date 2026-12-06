# FIP-03 — Approximate preservation and a bound on momentum drift

Status: quantitative conditional theorem and exact rational synthetic controls. No experimental physical validation.
Purpose: turn the exact FIP-02 sufficient structure into a falsifiable inequality, without training a map constrained to conserve momentum.

## 1. Domain and independently specified structure

Use dimensionless, calibrated canonical coordinates z=(Q,r,P,p) on a convex reflection-symmetric cube D=[-R,R]^4. J is the fixed canonical antisymmetric form with e_Q^T J=e_P^T. Let F be a C¹ map defined on a neighborhood of D, with Jacobian A(z). The drift Δ(z)=P(F(z))-P(z) is the held-out quantity.

Define three structural defects:
- translation-generator defect t(z)=A(z)e_Q-e_Q;
- canonical area defect E(z)=A(z)^T J A(z)-J;
- reflection defect ρ=sup_D |P(F(-z))+P(F(z))|.

Uniform bounds (not sample maxima): ε≥sup_D ||e_Q^T E||₁, τ≥sup_D ||t||₁, L≥sup_D ||A||∞, with induced matrix infinity norm. All are scale-dependent. E measures infinitesimal canonical area preservation, t measures response to a common positional displacement, ρ measures reflection covariance. None impose Δ=0. Reflection uses paired output readings, not comparison of P before and after on a single trajectory. It is not obtainable from relative observables alone.

## 2. The bound

**Theorem.** For every z in D,
```
|Δ(z)| ≤ ρ/2 + ||z||∞(ε+τL).
```
Proof: distinguish the two slots of the bilinear form. Since e_Q^T J=e_P^T,
```
DΔ = e_Q^T J A - e_Q^T J
   = e_Q^T (A^T J A - J) - t^T J A.
```
The triangle inequality, dual norms and the fact that J is a signed permutation imply ||DΔ||₁ ≤ ε+τL. The line from -z to z lies inside D; integrate to get |Δ(z)-Δ(-z)|≤2||z||∞(ε+τL). Also |Δ(z)+Δ(-z)|≤ρ because the input P's cancel. Add the two inequalities and divide by two. No assumption of exact closure or conservation is used.

With zero defects the bound recovers FIP-02 (on the cube). For a sequence of n applications satisfying the same bound and remaining in D, triangle inequality gives n times the one-step bound; no bound for escape from D or arbitrary unbounded time is asserted.

For measurements, finite-difference Jacobians require a certified error budget. A sample maximum is not a bound on a continuum. If each output is measured with per-coordinate absolute error η, a centered finite difference with spacing h incurs worst-case measurement error η/h, in addition to truncation error ≤ h² M₃/6 if the directional third derivative is bounded by M₃. Thus taking h→0 on noisy data is not safe.

## 3. Frozen synthetic controls

The independently specified family first applies a relative harmonic kick and a common-mode kick:

p'=p-3r/20, P'=P+aQ³+bP³+c.

Then drift r'=r+p'/12, Q'=Q+P'/50. Five choices of parameters: ideal (0,0,0); constant kick (0,0,1/20); nonlinear symplectic (1/30,0,0); nonlinear drag (0,1/30,0); mixed (1/30,1/40,1/50). The second nonlinear example is an expanding common momentum map (called "nonlinear_drag" in code for continuity of control labels); it is not physical dissipative friction for positive b. No data were used to tune this family.

Compute every Jacobian and structural defect as exact polynomials with rational coefficients. Bound each polynomial on [-R,R]^4 by the sum of absolute coefficients times R to the monomial degree. Check a separate 7×7×7×7 grid at R=1/2,1,2 (15 cases, 36,015 state/control pairs), both the local differential inequality and the global state-dependent bound. Independently calculate centered finite differences using h=1/1000 and compare to analytic Jacobians (576,240 scalar derivative checks). Cubic derivative error ≤ 1/30 * h² for the largest cubic coefficient; drift coordinates include additional fixed scale factors smaller than one.

At R=1:
| Control | Observed largest | Certified upper bound |
|---|---:|---:|
| Ideal | 0 | 0 |
| Constant kick | 0.05000 | 0.05000 |
| Nonlinear symplectic | 0.03333 | 0.11730 |
| Nonlinear expanding common-mode | 0.03333 | 0.10000 |
| Mixed | 0.07833 | 0.21485 |

No violation among these controls. The constant-kick case saturates the reflection term: the coefficient 1/2 cannot be universally reduced. The looser bounds in the nonlinear models are genuine conservative effects of norm bounding, not measurement failures. Maximum finite-difference error at R=1 is about 3.33e-8; all arithmetic exact.

Reproduce:
```sh
python3 structural_stability_audit.py > rerun.json
cmp rerun.json structural_stability_audit.json
```

## 4. Discriminating next step

The bound is mathematical; it does not derive the canonical form J from an interface. Next, FIP-04 must test candidate additional operational information that could identify J independently. A promising minimal alternative is to measure the composition of calibrated local perturbations (response to pairs of independently controlled operations), compare full versus relative-only access, and ask which local antisymmetric form is identifiable. Avoid choosing J by demanding P conservation. Test coordinate rescaling and non-symplectic controls, and explicitly retain alternative forms if the evidence does not identify one. Then seek a suitable real-data intervention protocol.
