# IPD-55 — Erroneous margins dominate discordant middle comparisons

Mean edge-weighted fractions and changes across 30 configuration-by-training cases per row. Positive/negative wins are fractions of all comparisons, restricted to opposite-sign cases.

| Model | Anchor | Opposite signs | Positive wins | Negative wins | Raw pooling ΔD | Rank pooling ΔD |
|---|---|---:|---:|---:|---:|---:|
| Raw | Weak | .15509 | .08653 | .06855 | +.00899 | +.01096 |
| Raw | Middle | .40628 | .18323 | .22305 | −.01991 | −.01448 |
| Raw | Strong | .26768 | .14878 | .11890 | +.01494 | +.01898 |
| Core | Weak | .18233 | .10594 | .07638 | +.01478 | +.01332 |
| Core | Middle | .35991 | .17788 | .18203 | −.00208 | +.00488 |
| Core | Strong | .26474 | .14356 | .12118 | +.01119 | +.00827 |

For raw middle scores, the erroneous margin dominates roughly 55% of discordant comparisons. The projected core reduces this asymmetry to nearly even. Per-record rank normalization reduces the raw middle penalty but leaves it negative, so a change of score scale alone is insufficient in this audit. Core rank pooling yields a small middle gain. All 180 raw pooling changes matched IPD-54, and their discordance-plus-tie decomposition was replayed exactly within 1e-12.

This explains the direction of the pooling change algebraically. It leaves the origin of the raw middle-regime ambiguity open. Next examine whether the most negative margins concentrate in distance-two alternatives with a particular shared-neighbor structure, with topology held fixed across anchors.
