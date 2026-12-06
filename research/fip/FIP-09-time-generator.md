# FIP-09 — From preserved transition geometry to a conserved generator

Status: exact conditional qubit theorem, numerical controls and real-data source acquisition, not a novel law of nature.
Depends on FIP-08.

## 1. Geometry implies allowed transformations, not a unique evolution

In a calibrated pure two-level state model, r,s in the unit sphere S² have transition probability p(r,s)=(1+r·s)/2. Assume that the time transformations preserve these probabilities for *every* pair. This is stronger than preservation of an arbitrary finite readout; the quantum state-space hypothesis is independently needed. FIP-08 supplies a possible operational route under complete effects and reversibility, not a derivation of complex quantum theory.

For any such map T, the images of the three basis vectors are orthonormal since their mutual inner products are preserved. Let R have these images as columns. Then the coordinates of T(r) in that basis are T(r)·T(e_i)=r·e_i, so T(r)=Rr. Thus the allowed transformations are orthogonal without imposing linearity. A continuous family starting at identity has determinant +1.

Assume now independently that physical time evolution is an autonomous C¹ one-parameter group, R(t+s)=R(t)R(s), R(0)=I, with calibrated time t. Differentiate at s=0: dR/dt=R(t)Ω where Ω=R'(0). Differentiating orthogonality gives Ωᵀ=-Ω. In three dimensions Ωr=ω×r for one constant vector ω, hence R(t)=exp(tΩ). The direction and rate ω are identifiable from time-dependent interface responses, not from static transition probabilities alone.

Define Q_ω(r)=ω·r. Then dQ/dt=ω·(ω×r)=0: the generator supplies a nontrivial conserved scalar when ω≠0. Its spectral interpretation in quantum mechanics is H=ℏ ω·σ/2 plus an unobservable scalar multiple of the identity, using independently accepted Pauli correspondence and action scale ℏ. The expectation of H and its spectral distribution are constant under this autonomous unitary evolution. The energy interpretation requires that time action really be the physical closed-system time translation, not an externally driven rotating frame or arbitrary protocol parameter. Neither absolute energy offset nor ℏ follows from a static interface.

For higher-dimensional pure rays, Wigner's theorem relates transition-probability symmetries to unitary/antiunitary maps; a continuous one-parameter unitary lift and Stone's theorem then supply a self-adjoint generator. Do not overlook the phase-lift hypothesis. See MIT Quantum Theory I Lecture 18, https://ocw.mit.edu/courses/8-321-quantum-theory-i-fall-2017/e50659071ed2c74e975e72b70d473ee3_MIT8_321F17_lec18.pdf ; one-parameter lift discussion https://matfiz.github.io/kvantine-mechanika/en/lectures/35/ . Our qubit proof is self-contained and elementary; the higher-dimensional result is established mathematics, not a new TMI theorem.

## 2. Negative controls separating the assumptions

- Static geometry fixes neither ω nor its direction; all rotations preserve the same transition kernel. Across the full SO(3) group the only invariant scalar function on S² is constant (transitivity).
- Time-dependent rotations about x followed by y are individually isometric but have no shared nonzero conserved linear functional (the common fixed-axis intersection is zero). Hence transition geometry alone does not even guarantee an autonomous generator or conserved linear charge.
- Discrete sampling alias: rates differing by 2π/Δt about the same axis induce identical maps at integer multiples of Δt, yet different half-step maps. The interval calibration alone does not determine frequency without bandwidth/short-time restrictions.

## 3. Numerical tests

128 frozen random directions/rates, Δt=1/8, recover the generator from nine transition probabilities for the three basis preparations and three basis probes at the first nonzero time. All 23 later times (2Δt,…,24Δt) and one independently selected initial vector held out from fit. An orthogonal projection is used only as a candidate fitting step, never as evidence that the data are physical rotations.

- Ideal max generator error 3.50e-15, max matrix forecast error 1.30e-14, max charge drift 4.88e-15 (floating arithmetic).
- Synthetic finite-shot control with 4096 binomial shots per transition probability: forecast RMSE averaged over trials 0.08552 in matrix entries vs static identity 0.66514; candidate wins 128/128. However inferred-charge max drift per trial has median 0.1214 and worst 0.4662 (unknown generator error); this rejects claiming exact inferred invariance from noisy calibration.
- Switched-axes control: max orthogonality defect 3.31e-16, group defect ||R(2)-R(1)^2||F=1.8041; smallest singular value of joint fixed-axis constraints 2.1259, so no common nonzero linear charge. Frozen first-time charge drift reaches 0.5395.
- Alias control: rates 1 and 51.26548 yield sampled map differences <2.8e-14, half-step difference 2.8284.

Two byte-identical runs. All controls synthetic, not hardware evidence.

## 4. Acquired independent physical-data candidate for FIP-10

Published Hamiltonian learning on Sycamore (Hangleiter et al., https://doi.org/10.1038/s41467-024-52629-3) specifies matrix-valued time responses with pre/post ramp calibration but raw data and code available upon request, not directly obtained. Ficheux et al., https://doi.org/10.1038/s41467-018-04372-9 also says raw data on request. No communication sent. Other metadata screened: Zenodo 15092966 (controlled time-dependent sensing), 15080351 code, 4061970 (static tomography), 6477566 (paper PDF only), 15797402 (oscillating atom Ramsey/Rabi).

A stronger publicly downloadable candidate is the authors of, Bounded-Error Quantum Simulation via Hamiltonian and Lindbladian Learning, https://doi.org/10.1103/s96t-n8tx ; preprint https://arxiv.org/abs/2511.23392 ; data https://doi.org/10.5281/zenodo.17750419 . All four files downloaded, checksum matched and ZIP CRC passed:
- state1_2.zip (400 MAT entries), SHA256 8060f1abb5566f5bd7a560610a7481421baa91d9ff0c4ff649778996c1c8b66e;
- DataHLBicL51Ions.zip (11 time-labeled MAT entries), SHA256 dbc5b744b27719bd87e65ac11cdfc12c2cda5af13301377f322c5c8d9bbf9eb5;
- NeelDataZ51.zip (one experimental MAT entry), SHA256 cb8fab2b025c6675bcdb63afb1876eb6d56394f183b110e85a35f8d06d2f1d3e;
- ReadMe.txt, SHA256 63bb190be4fc01bf2daf75c2f45d72b7c6d14d28ce1cf993761425c88abe39ec.

No actual MAT numeric values inspected. README defines bit-to-ion indexing and time units. Paper independently identifies approximate X–Y symmetry as candidate Hamiltonian structure and total magnetization as consequence; this is a known expected positive/negative control, not a novel predicted law. FIP-10 should inspect MAT structure metadata/calibration, freeze an independent inference test on early/randomized data (do not impose X–Y equality) and predict holdout magnetization on 51-ion Neel z-basis data. Include controls for open-system dissipation and initial state/readout errors. If independent basis/initial settings are not present in archive, preserve the blocker and downgrade to direct held-out conservation diagnostic only; do not assume missing basis labels. This is a path toward obtaining a genuine experimentally testable conserved charge distinct from the fitted geometry.

## Reproduce
```sh
python time_generator_audit.py > rerun.json
cmp rerun.json time_generator_audit.json
```
Use Python with NumPy as in FIP-07. Global goal remains open.
