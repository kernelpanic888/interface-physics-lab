# FIP-16 — How much transfers to a held-out preparation?

All 43 tomographic matrices in the four FIP-12 hardware files have 16 preparation columns aligned to their respective reference. The archive offers no extra preparation within these repeated families for an independent test of the original full-data weights. FIP-16 therefore cross-fits the selection procedure. Each fold hides one preparation at all counts and refits three candidates and three controls on the other 15. The result at each rank is pooled over different fitted vectors. This is a retrospective generalization check and cannot certify a fixed physical observable.

| Hardware family | Selected ranks passing /3 | Changing-control ranks passing /3 |
|---|---:|---:|
| q0q1 delay | 0 | 0 |
| q0q1 CNOT elsewhere | 0 | 0 |
| q0q1 X elsewhere | 3 | 0 |
| q0q5 delay | 0 | 0 |
| q0q5 CNOT+X elsewhere | 0 | 0 |
| q0q5 X elsewhere | 3 | 2 |
| RZX | 0 | 0 |
| RZZ | 0 | 0 |

Six of 24 candidate ranks and two of 24 controls passed the protocol threshold. The six passing candidate ranks concentrate in the two X-elsewhere settings. Held-out RMS across all individual predictions was 0.10636 for candidates and 0.34897 for controls. At least one absolute held-out drift exceeded 0.05 in 182 of 384 fold-specific candidates and 219 of 384 controls; this secondary per-preparation statistic differs from the primary RMS criterion. These dependent counts do not estimate a population success probability.

FIP-12's 15/24 versus 0/24 tested later repeat counts with the same preparations used in selection. Changing the training set also changes estimated coefficients, so a change in pass counts cannot be assigned uniquely to preparation dependence. The new comparison restricts claims about generalization. A fixed-weight test on additional measured states with independently checked calibration remains open. Next discriminator: determine whether the X-elsewhere results survive normalization against the overall size of each operation's change and comparison with random unit covectors trained on no data. The two passing changing controls motivate this check.

Source DOI 10.5281/zenodo.18759706. Protocol commit 4c55555e. The JSON includes every split, vector, spectrum and signed prediction. An independent symmetric eigendecomposition of the training scatter matrix reproduced the magnitudes for all 128 splits within numerical tolerance. Run preparation_holdout.py with the hardware ZIP as its sole argument; numpy required.
