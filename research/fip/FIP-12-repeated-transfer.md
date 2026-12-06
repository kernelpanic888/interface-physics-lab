# FIP-12 — Predicting conserved observational directions from one physical operation

Status: new empirical out-of-fit repetition prediction on released hardware data. Partial positive and negative controls; not a demonstrated universal physical invariant or fundamental law.
Depends on FIP-07–11.

## Source

Y. Liu, J.R. Seddon, T. Kohler, E. Onorati, T.S. Cubitt, Robust Lindbladian Estimation for Quantum Dynamics, https://arxiv.org/abs/2507.07912 , hardware data https://doi.org/10.5281/zenodo.18759706 . Source archive hash e865d4209dc36fb9f2053b4d19e418b0005f620bc1d0f918cd6a7275797461e9, size/MD5/CRC checked in FIP-11. These are actual tomographic expectation estimates from hardware, not raw shot-level records; authors' README gives independently labeled product-Pauli preparation columns and Pauli-string measurement rows. No use of their fitted Lindbladian or ideal matrices. Frozen FIP-12-protocol.md before inspecting numeric values.

All four hardware datasets screened (43 matrices): unique 16×16 labeled row/column grids, no raw estimate outside [-1,1] beyond numerical tolerance. Gram matrix conditions 10.76–11.91. Eight repeated families: two coherent gate families RZX/RZZ in Perth q3q5 (1,3,5 repetitions), three types of idle/context operations each in Perth q0q1 and q0q5 (1,5 layers). All included; no exclusions.

## 1. Dynamic admissibility from one observation

Let B0 be the measured identity/preparation matrix, B1 the observed single operation responses. Suppose common invertible preparation and measurement maps S,M with B_n=M G^n S. Then F=B1 B0^-1=M G M^-1, hence prediction
B_n = F^n B0.
This relation is gauge invariant in the sense that a consistent re-coordinate change sends F to a similar matrix while preserving predicted physical table entries when transformed back. Common calibration and stationary repeated operation are substantive assumptions.

Fit F without imposing trace preservation, unitarity, positivity or conserved observables. Synthetic ideal rotation and contraction controls under arbitrary invertible S,M reproduce exact later powers, preserve their known fixed covectors, while a switched-step control fails stationary-power prediction.

Mean of held-out RMSE across ten later-repetition tables (exclude II row):
- one-step power forecast .07597
- frozen identity table .30323
- frozen one-step table .24540.

Power beats both simpler baselines in 8/10. Explicit failures: idling_x_elsewhere on both q0q1 and q0q5 (power .0760/.0899, static-one-step .0416/.0260). Forecasts have 11 out-of-range nonidentity entries total across 2400. No clipping. Coherent RZX power forecast at 3/5 repeats gives .0495/.0934; RZZ .0624/.1063. Longer errors accumulate. This is evidence of useful predictive stationary composition for some settings, not exact time group or physical channel validity.

## 2. Predict approximate conserved observables without naming them in advance

An operational linear observable is a coefficient vector w over the 15 nonidentity measured Pauli expectation rows. Initial and repeated output values across the 16 preparations are wᵀ B0 and wᵀ B_n. Exact zero training drift wᵀ(B1−B0)=0 implies wᵀF=wᵀ when B0 invertible. If stationarity holds, all later wᵀF^n=wᵀ; this is a mathematical consequence, not a fitting penalty.

For approximate invariance, write d=wᵀ(B1−B0), then
wᵀ(B_n−B0) = d B0^-1 (I+F+…+F^(n−1)) B0.
Thus a small one-step difference alone does not ensure arbitrarily long conservation, especially if powers or Gram inversion amplify errors. The equality assumes exact stationary composition, which was separately tested above.

Select three least-changing orthonormal covectors by smallest singular vectors of one-step difference only, excluding trivial identity readout, and three most-changing controls. Freeze coefficients and evaluate held-out repetitions. Descriptive criterion RMS drift ≤.05 across preparations at training and every held-out repeated count. No individual preparation or later time was used in selection.

| family | fixed candidates passing /3 | changing controls passing /3 |
|---|---:|---:|
| q0q1 delay | 3 | 0 |
| q0q1 cnot context | 1 | 0 |
| q0q1 x context | 3 | 0 |
| q0q5 delay | 2 | 0 |
| q0q5 cnot+x context | 2 | 0 |
| q0q5 x context | 3 | 0 |
| RZX | 1 | 0 |
| RZZ | 0 | 0 |

**15/24** selected candidate directions pass on all available repetition tests; **0/24** changing controls pass. Mean held-out RMS across candidate/repeat combinations .04421 vs .47541 for changing controls. Nine nontrivial candidate failures retained; worst individual held-out drift in selected directions .214. RZZ is a full negative fixed-direction case despite reasonable power prediction. A successful prediction of stationary composition does not automatically imply exact conservation. Conversely the two failed composition cases still have nearly fixed directions.

This is an empirically tested proposal for approximate invariants learned from operational responses without inserting a target conservation law, for a finite measured subset and finite repetitions. However vector coefficients and residual norm refer to the nominal measurement coordinate geometry; cannot interpret them as a physical energy, momentum or exact quantum observable without independent calibration. The directions are selected from same preparations then tested at newly evaluated repeated counts, not independent new initial states. No shot-level covariance available, no confidence bounds or multiple-testing significance implied.

## 3. Next discriminator FIP-13 — from fixed space to physical operator algebra

For a true unitary U, the fixed observable algebra is commutant of U. Recovering a nontrivial space of approximately fixed measured covectors is an opportunity to check whether it has the *algebraic closure and structure* expected of a physical symmetry, rather than merely small readout variance. Learn approximate fixed subspace from one-step data without using nominal target gate labels, compare to algebraic candidate generators identified from operator structure. In the RZX/RZZ cases, compare nominal Pauli commutants only afterward, and explicitly test sensitivity to unknown calibration and noise; identify generator up to phase/spectral alias, not uniquely from the commutant. Test residuals at held-out repeats (now retrospective) and look for additional repeated datasets or independent calibration where available.

A candidate principle should explain which form of operational closure gives not only individual invariants but a stable algebra of conserved observables. Physical interaction admissibility, connecting observable algebra to actual generator without assuming it, and novel physical prediction remain open. Global goal active.

## Reproduction

Run with bundled Python 3.12/NumPy:
```sh
python repeated_transfer_audit.py > rerun.json
cmp rerun.json repeated_transfer_audit.json
```
Two runs byte-identical; complete matrices, selected covectors, residuals, eigenvalues and predictions in JSON.
