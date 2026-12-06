# FIP-04 — An interface richer than state distinguishability

Status: exact algebraic identification result, synthetic tests, and independently located physical precedent. No claim of novel physics.
Depends on FIP-01–03.

## 1. Candidate operational interface

Two operations may return a system to its original visible state yet leave an observable *record of their order*. Seek an interface that reads both displacement endpoints and the phase of a closed ordered loop compared with a reference arm. A global phase on an isolated quantum state without a reference is not a measurable record.

Mathematical model: operations form a group G modulo a central phase subgroup Z. Assume quotient V is abelian (displacement labels add), and choose U(v) above each label v. Define the measured loop
C(v,w)=U(v)U(w)U(v)^(-1)U(w)^(-1) ∈ Z.
Changing representatives by central phases cannot change C. It is a commutator, not the final displacement (which vanishes).

## 2. Derive the alternating structure

Centrality gives [ab,c]=[a,c][b,c] and [a,bc]=[a,b][a,c]. Therefore
C(v+v',w)=C(v,w)C(v',w), and similarly in the second argument.
Also C(v,v)=1, C(w,v)=C(v,w)^(-1). Thus C is an alternating bicharacter, derived from the group and centrality assumptions, not assumed as a conservation law.

For V=F_p^d, p odd prime, and phase subgroup Z=F_p (additive), C is an alternating bilinear form B over F_p. It is determined by d(d-1)/2 ordered basis-pair reads. Nondegeneracy is a separate test, not guaranteed by the theorem. In dimension four six readings determine it.

For continuous V=R^d with continuous U(1)-valued bicharacter, the character of each additive one-parameter subgroup has form exp(i times a linear real parameter); joint continuity and additivity imply C(v,w)=exp(i B(v,w)) for a real alternating bilinear B (calibrated infinitesimal phase slope resolves the 2π ambiguity). If B is nondegenerate, it defines a constant symplectic form on V. This does not assert that every physical interface has central phase readout, nor that a local state-dependent form is closed.

**Candidate admissibility principle:** preserve the operationally measured composition record. For an invertible linear map A on V,
C(Av,Aw)=C(v,w) for all v,w iff A^T B A=B (for continuous V use arbitrary scaling of v to resolve phase wrapping). In finite fields equality is modulo p. This gives the symplectic group from an operational input not containing the momentum invariant. However it only restricts operations postulated to preserve the record. A physical evolution need not preserve it.

## 3. Exact synthetic identification

A finite central extension oracle generates loop readings by multiplying four operations, with unknown form B and optional arbitrary section-dependent phase. It uses a deliberately distorted control coordinate system. The estimator reads six basis loops and predicts other loops, not fitting a conserved quantity.

| Field | Basis reads | Held-out loops | Forms compatible with relative-only read | Nondegenerate compatible forms |
|---|---:|---:|---:|---:|
| F₃ | 6 | 3000 | 243 | 162 |
| F₅ | 6 | 3000 | 3125 | 2500 |
| F₇ | 6 | 3000 | 16807 | 14406 |

All 9000 held-out loop phases, 9000 changes of representatives, 9000 orientation reversals and 9000 additivity checks pass. Exact enumeration confirms that fixing just the r,p pairing leaves p^5 forms, (p-1)p^4 of which are nondegenerate: for each of the four remaining cross entries the Pfaffian is affine in the unobserved Q,P entry with nonzero coefficient. Thus even nondegeneracy plus relative read does not fix the full form.

Endpoint-only displacement labels cannot distinguish a scale of Q alone from a canonical squeeze (Q scaled by a, P by a^-1). Both preserve additive endpoint composition. Loop read rejects the former and accepts the latter. A global reversal also preserves B. Tests are exact finite synthetic controls; two byte-identical runs.

```sh
python3 loop_interface_audit.py > rerun.json
cmp rerun.json loop_interface_audit.json
```

## 4. Independent physical precedent and limits

M. Pechal et al., *Geometric Phase and Non-Adiabatic Effects in an Electronic Harmonic Oscillator*, PRL 108, 170401 (2012), DOI https://doi.org/10.1103/PhysRevLett.108.170401 ; full preprint https://arxiv.org/pdf/1109.1157 (v2 inspected).

The experiment uses a superconducting qubit as an interferometric phase reference while driving an electronic harmonic oscillator around paths in quadrature space. The straight-path control has matched amplitude modulation and no enclosed area; the experiment subtracts its phase. The paper reports opposite signs for reversed orientations and geometric phase proportional to signed area in the slow-drive regime; nonadiabatic deviations and reduced visibility are also reported. Thus an extra phase observable beyond displacement endpoints is physically realizable in an established system. This is a literature contact, not a reanalysis of raw data and not evidence that classical coupled oscillators in IPD possess the same phase interface. The paper's phase-space area itself uses a calibrated oscillator model, and its qubit readout compares two conditional oscillator trajectories. Do not identify it directly with the finite commutator oracle without additional modeling.

## 5. Next discriminator (FIP-05)

Extract numerical reported shape-ratio and orientation data from the identified physical experiment, preserve original source and measurement/model separation, evaluate predictions from one calibration with other shapes held out, and compare endpoint-only, unsigned-area and signed-area competitors. Determine whether raw data provide independently calibrated area; if only plotted or derived data are available, explicitly bound the claim. A separate experiment would be needed to test preservation of the reconstructed form by free evolution; FIP-02 then supplies conditional momentum predictions, not a law for the trapped oscillator. The global goal remains open.
