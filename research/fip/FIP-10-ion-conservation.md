# FIP-10 — A real conservation-law test on 51 trapped ions

Status: positive approximate first-moment diagnostic and negative spectral-sector diagnostic on real raw outcomes; independent Hamiltonian reconstruction blocked by missing setting map. No novel physical law, no claim that fundamental magnetization conservation is violated.

## 1. Source and independent information

T. Kraft et al., Bounded-Error Quantum Simulation via Hamiltonian and Lindbladian Learning, https://doi.org/10.1103/s96t-n8tx ; preprint https://arxiv.org/abs/2511.23392 ; raw data https://doi.org/10.5281/zenodo.17750419 . FIP-09 verified all archive checksums; FIP-10-protocol.md fixed before looking at actual Neel shot values.

Paper's physical model is long-range XX+YY (XY spin model), approximate symmetry checked by authors' Hamiltonian learning. The paper's Section III and Appendix B distinguish local/global dephasing, open evolution, and known experimental imperfections. The data archive README defines bit order and eigenvalue signs, so the separate Neel z-basis outcomes have independently labeled observable data. The source's known symmetry prediction is prior, not a new TMI prediction.

### Missing settings audit

Scanned MAT metadata of all 412 files (400 10-ion + 11 51-ion learning + 1 Neel); every file contains only one variable dataT cell. No file with per-ion preparation and measurement basis assignments. 51-ion learning cells are 50×51 arrays: first column setting ID 1…200, then 50 shots, all 200 IDs present at each time. Some setting groups have 4, 5, or 6 batches. A setting ID is not a map to 51 different input Pauli eigenstates and measurement axes. 10-ion files likewise contain 21 time steps and 50-shot batches, but without basis mapping. A scope-limited search of title, archive name and supplement did not locate the map. No communication sent.

Thus cannot independently learn XX and YY coupling parameters from the randomized measurements using only supplied information. This is a concrete identifiability/access blocker for that particular experiment, not for the whole research goal. We do not silently use author's inferred couplings as own reconstruction or guess a random seed. The fallback below is a separate direct test of the known structure's consequence.

## 2. Exact conditional law from local structure

Let Jz=Σ_i Z_i, with conventional Pauli signs. For H=1/2 Σ_ij (a_ij X_iX_j+b_ij Y_iY_j) plus terms commuting with Jz,
[H,Jz]=i Σ_ij (b_ij-a_ij)(X_iY_j+Y_iX_j).
Hence equality a_ij=b_ij makes the commutator zero; even a local mismatch only enters via the difference. Operator norm ≤2Σ|a-b|, so in units where H is an angular-frequency generator the coherent part of |d⟨Jz⟩/dt| is bounded by that sum times 2. If H is in energy units divide by ℏ.

If additionally each jump L commutes with Jz, then L and L† commute with every spectral projector Π_m and the adjoint dissipator L†Π_m L−{L†L,Π_m}/2=0. Thus **the full distribution of Jz**, not merely its expectation, is constant under that restricted open-system generator. Collective or local Z dephasing is compatible; spin-flip loss is not. This is a known quantum commutator argument, not novelty. Synthetic 2-ion matrix tests verify the equal/unequal XY commutators, projector preservation under Z dephasing, and violation under a lowering/raising jump. An equal mixture of two opposite sectors can have the same mean as a central-sector delta while changing the distribution completely.

This is an actual discriminating prediction of structure: phase symmetry of the interaction restricts transfers among magnetic sectors. Exact equality of a,b is not established by data in this run.

## 3. Direct experimental check

Independently decoded both by integer bit_count and explicit bit shifts. All 11,000 outcomes pass range and exact integer checks, 20 cells×11 times×50 shots. No exclusions; all outliers retained. The 51-bit Z outcome maps to Jz=51−2×popcount. Ideal alternating preparation starts Jz=-1.

| time | measured mean Jz | probability Jz=-1 | distribution TV vs time 0 |
|---|---:|---:|---:|
| 0 ms | -1.062 | .700 | 0 |
| 1 ms | -1.006 | .599 | .103 |
| 2 ms | -.864 | .540 | .162 |
| 5 ms | -1.120 | .420 | .282 |
| 10 ms | -1.336 | .356 | .346 |

All 11 times, complete histogram, relative differences, cells and uncertainty in JSON. Max mean deviation from t0=.394 (passes frozen 1-unit descriptive tolerance). Max sector probability change=.344 (fails frozen 0.05 tolerance). SD increases from 2.003 to 3.128. Notably, exact observed sector is already only 70% at t0 rather than ideal 100%, so readout/preparation cannot be assumed perfect.

At 10 ms relative to 0 ms:
- paired-cell-bootstrap mean change -0.274, 95% percentile interval [-.566,.034];
- unpaired-cell sensitivity [-.542,-.012];
- sector probability change -.344, paired interval [-.389,-.301], unpaired [-.391,-.299].

The pairing is archive-index pairing only; independent shots and paired batches not asserted. These are descriptive conditional bootstrap intervals, not a complete physical error budget. All 10 later sector intervals exclude zero in the paired analysis. Even very large outcomes such as -31 and -29 are retained; no outlier-driven redefinition of success. Exact preservation of the **observed** sector distribution fails strongly, while the mean is approximately stable on this measure. The distinction matters: a small measured mean drift does not prove all interactions preserve Jz. Measurement fidelity may depend on time/setting; actual symmetry breaking, dissipation, calibration and preparation errors are not separately identified. Do not infer physical decay mechanism or violations of foundational laws from this alone.

## 4. Relation to global TMI goal and next step

We can now derive the conditional charge and a stronger measurable prediction from concrete operator structure. The independent inference of that structure is still missing here. The next FIP-11 test should target the distinction between mean conservation and full charge-sector conservation more generally, including independent experimentally identifiable transitions. In the current 51-ion data, fit competing descriptive sector-transition models on early time distributions and freeze late-time predictions (known initial readout noise included); compare symmetric redistribution, biased drift, and identity. This will test whether near-constant mean alone masks transitions, not attribute mechanism. In parallel scope, identify a different open experiment with explicit preparation/basis settings and separately measured time responses so the Hamiltonian or transfer generator can be learned without imposing the charge symmetry. Avoid returning to merely fitting invariants after observing all holdouts: current data are now known and any split is retrospective. The full objective is active and not established.

## Reproduction
```sh
work-pechal-venv/bin/python ion_magnetization_audit.py > rerun.json
cmp rerun.json ion_magnetization_audit.json
```
Uses numpy/scipy; both runs byte-identical. Archives unchanged.
