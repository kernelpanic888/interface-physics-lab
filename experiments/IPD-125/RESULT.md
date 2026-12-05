# IPD-125 — Prefix-only core phase centering
Frozen protocol 3a24a44. 960 unique folds; phasor norms preserved and the half-frequency target unchanged. Middle nominal-to-measured transfer, 10ms horizon:

|Test repeat|Median MSE reduction with centering|Networks improved|Median core support before/after|
|---|---:|---:|---|
|1|34.1%|20/20|.396/.863|
|3|19.4%|19/20|.407/.883|

Same-domain measured median changes −0.4% and +0.1%; nominal same-domain −0.1% and −0.5%. Reverse measured→nominal transfer +0.8% and −0.5%. Weak anchor changes small. Strong nominal→measured improves 41.1%,21.2%. All horizons and anchors retained.

Thus per-record core offset inferred from earlier samples explains a portion of statistical transfer failure; it is not an intervention in circuit dynamics, and the half-phase occupancy mismatch remains unchanged by construction. The physical reason for that mismatch remains unresolved. Next: whether actual relative half-phase bias can be attributed to constant timing delay by testing the core-derived half-delay correction on measured and nominal phase occupancy, with an explicit bound on the size of the correction.
