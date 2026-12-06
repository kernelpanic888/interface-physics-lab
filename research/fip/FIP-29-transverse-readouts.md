# FIP-29 — A stabilizer predicts two zeros; how often do the instruments agree?

Under a pi rotation about X, the nominal +X input is unchanged and Pauli Y and Z reverse. For a channel covariant under this rotation, its output on that input is also unchanged by conjugation. Each of the two ideal expectation values must therefore equal its own negative, hence vanish. This statement does not require the gate to implement an ideal X or require its X expectation to stay at +1. It is an expectation prediction about repeated binary readings, not a prediction that any single shot gives zero. Faithful source preparation and readout transformations are necessary to connect the argument to hardware counts.

Uncorrected tomography counts from the existing 88 IBM Brisbane runs (FIP-19). At 10,000 shots per setting, the maximal standard error for a signed binary mean under independent, identically distributed shots is 0.01. The frozen engineering tolerance is 0.05; no independence across jobs or experimental coverage is inferred.

| Nominal zero contrast | Within 0.05 /88 | Median signed | Median absolute | Maximum absolute |
|---|---:|---:|---:|---:|
| Y on +X | 25 | −0.0673 | 0.0673 | 0.1418 |
| Z on +X | 23 | −0.0701 | 0.0701 | 0.1338 |
| half X(+Z) minus half X(−Z) | 88 | +0.00115 | 0.00545 | 0.0209 |
| half Y(+Z) plus half Y(−Z) | 49 | −0.0455 | 0.0455 | 0.1122 |
| half Z(+Z) plus half Z(−Z) | 45 | −0.0498 | 0.0498 | 0.1086 |

Both primary transverse means passed together in 21/88. All three paired contrasts passed together in 44/88. As an observable-specific control, X on +X fell within the same zero band in 0/88. The half-difference has unit-normalized contrast (a 0.05 tolerance corresponds to a full difference of 0.10). It also cancels a common additive X-readout offset; this particular success cannot independently validate gate symmetry. The persistent negative medians in Y/Z demonstrate a residual at the full apparatus level. A matched identity channel, paired opposite-axis preparations and interleaved calibration would help separate preparation, gate and readout contributions. This archive lacks the matched identity reference; it does not identify a cause or provide a new physical replication.

Protocol f8b4f90e. Source acquisition and Pauli-index convention are documented in FIP-19. Every per-shot memory list matched its count table. Run transverse_audit.py with the pinned independent-x/source.zip; byte-identical repeat verified. The included scatter shows all runs. The next discriminator is a sign-reversed readout calibration or independently measured identity reference for the same preparation, evaluated on held-out runs.
