# FIP-11 — Mean conservation versus hidden transfers between sectors

Status: mathematical identifiability result and retrospective descriptive forecasting on FIP-10 experimental histograms. No independent physical mechanism established.

## 1. A stronger operational test for a conserved charge

For a finite sector transition model let X be the initial charge and Y the later charge coupled by the actual stochastic evolution. Suppose the law preserves the first moment **conditionally for every sector**: E[Y|X]=X. Then
E[(Y−X)²]=E[Y²]−2E[X E[Y|X]]+E[X²]=E[Y²]−E[X²].
Thus a process that preserves the conditional first and second moments preserves the charge almost surely. Conversely a mean-preserving conditional process can spread sector probability while keeping its mean fixed. When allowed sectors are separated by minimum gap g>0,
P(Y≠X)≤(E[Y²]−E[X²])/g² under the conditional mean hypothesis.
Without that hypothesis, no such moment formula follows. For any coupling, total variation between the marginal distributions of X and Y is ≤P(X≠Y); large marginal redistribution imposes a lower bound on changes in *any hypothetical coupling*, but does not identify individual spin flips or a physical trajectory.

For FIP-10 observed charge spacing g=2, the sector histogram change is large while mean drift is small. There are no observed same-shot before/after pairs and no independent validation of conditional first-moment conservation, so the conditional squared-jump bound cannot be applied as a physical estimate. The raw observed marginals have TV=.346 at 10 ms relative to t0. In particular it is not sufficient to match a single mean to infer all observable-sector transitions.

## 2. Retrospective forecasting

Use all FIP-10 52-bin histograms with empirical time-zero distribution as initial condition, including every rare outcome. Frozen retrospective protocol FIP-11-protocol.md (not blinded because previous report had already inspected later results). Fit only 1,2,3 ms, minimize squared probability residuals, freeze parameters, evaluate 4–10 ms. No adjustment of initial distribution to ideal preparation.

Four models:
- identity: no changes in observed sector;
- independent symmetric flips: each bit transitions both directions at rate a;
- independent asymmetric flips: per-bit rates a (0→1), b (1→0);
- symmetric count-space random walk: equal rates for neighboring count transitions with reflecting boundaries.

For first two flip models, transition from n down bits is the convolution of Binomial(n,1−q10) and Binomial(51−n,q01), with q01=a(1−exp(−(a+b)t))/(a+b) and q10 analogous. Independent check against the birth-death generator matrix exponential, stochasticity and expectation identity at four parameter/time combinations each. Fit deterministic global bounded optimization. All calculations preserve observed histogram mass.

| model | parameters (per ms) | mean late TV | mean late absolute charge error | mean late sector-prob. error |
|---|---|---:|---:|---:|
| identity | — | .30214 | .18057 | .30014 |
| symmetric independent flip | .003333 | .06764 | .22889 | .03351 |
| asymmetric independent flip | .003559/.003117 | .05189 | .08730 | .03357 |
| symmetric count walk | .083959 | .06376 | .18057 | .03772 |

At 10 ms actual exact-sector fraction .356; model predictions .700, .3053, .3051, .2987. All redistribution models outperform identity on full late distributions, but all spread the center probability too strongly by the last time. Asymmetric model has lowest late TV and lowest mean-charge error; it is not a validated physical model. It fits two rates vs one in alternatives; selection on these retrospective results is exploratory. No confidence bounds on those rate estimates, no physical dissipation inference.

## 3. Exact ambiguity: readout versus physical evolution

Even if a hypothetical physical system exactly conserves the charge distribution, a time-dependent measurement channel can produce the same observed distribution as physical sector mixing followed by perfect measurement. For any initial observed distribution p0 and stochastic transfer K_t, both (i) evolution K_t with identity readout and (ii) identity evolution followed by readout K_t give p0 K_t. Here the independent flip kernel gives a concrete instance. This is an observational non-identifiability statement; it is not a claim that arbitrary time-dependent readout is physically plausible on the actual apparatus.

Independent time-specific readout calibration, controlled preparation across sectors, or nondestructive paired observations are required to distinguish mechanisms. The archive lacks the randomized Pauli setting map (FIP-10). No causal reinterpretation of calibrated or noisy outcomes.

## 4. New data path: independently labeled transfer geometry

Screened source Franceschetto et al., Hamiltonian learning via quantum Zeno effect, https://arxiv.org/abs/2509.15713, dataset https://doi.org/10.5281/zenodo.17351462 . Metadata advertises experimental JSON; current public files list empty and files endpoint returns HTTP 403. Latest resolves same version. Recorded as a concrete source-access limitation, no bypass or communication.

Acquired stronger open source https://doi.org/10.5281/zenodo.18759706 (Robust Lindbladian Estimation for Quantum Dynamics, https://arxiv.org/abs/2507.07912). Metadata and actual hardware_demonstration_data.zip downloaded, MD5/size verified, CRC all members valid, SHA256 e865d4209dc36fb9f2053b4d19e418b0005f620bc1d0f918cd6a7275797461e9. Synthetic archives were not downloaded. Read README and metadata schemas, no numerical matrix values inspected.

The hardware archive contains independently labeled Pauli preparation and measurement rows/columns, identity Gram matrices and 16×16 tomographic transfer tables. Four device/qubit-pair configurations; ibm_perth q3q5 has RZX and RZZ gates at repeated counts 1,3,5 with same specified angle; two other Perth configurations have repeated idling layers. Source provides hardware calibration metadata. This is directly suitable for the next FIP-12: fit unconstrained transfer from single application without projecting to unitary, predict 3/5 applications and seek operational fixed subspace, compare to Gram-calibrated observations and independently labeled probes. Use held-out repetition data and independently derived observable predictions, avoid physically interpreting arbitrary similarity gauge. Distinguish repeated gate parameter from autonomous continuous physical time; cannot claim energy from it. Exact conservation requires more than reproduction of a fitted fixed point. This advances the original goal by testing dynamic admissibility and charges on explicitly labeled experimental inputs.

## Reproduction
```sh
OPENBLAS_NUM_THREADS=1 work-pechal-venv/bin/python ion_sector_models.py > rerun.json
cmp rerun.json ion_sector_models.json
```
Two identical runs. Global goal remains open.
