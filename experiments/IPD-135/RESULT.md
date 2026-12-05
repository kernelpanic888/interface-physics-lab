# IPD-135 — Matched acquisition-response proxy
Frozen protocol 2a2a669. 1,008 complete simulations, 1,512 restored drive/raw output hashes and sizes verified. Middle means across R1/R11:

| Candidate | λ | Half cosine | Half occupancy | Peak parity occupancy | Parent restoration error |
|---|---:|---:|---:|---:|---:|
|Forward|.01|.1266|−.1628|−.1943|.0132|
|Forward|.0001|.1465|−.1913|−.2064|.0002|
|Forward|.000001|.2100|−.2709|−.2760|<.0001|
|Zero-phase|.01|.2156|−.2635|−.2594|.0256|
|Zero-phase|.0001|.1821|−.2148|−.2180|.0039|
|Zero-phase|.000001|.2116|−.2388|−.2437|.0007|

Every candidate predicts aligned bias at middle, worsening the sign relative to per-leaf raw model; measured R1/R11 half means −.4053/−.3215 and parity +.2221/+.1812. Strong nominal remains uniformly aligned. Low filter-forward reconstruction error only demonstrates candidate self-consistency, not recovery of true physical input; IPD-85 inverse weak-equation validation failed. Actual acquisition implementation not known.

Next physical sensitivity: documented potentiometer X9C103 and coupling circuit; audit its manufacturer specifications and circuit source to determine whether the nominal index-to-coupling law is sufficiently constrained. If actual coupling gain cannot be inferred, report plausible sensitivity separately from calibrated behavior and test against independent uncoupled/weak/strong data before middle.
