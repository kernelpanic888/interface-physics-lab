# IPD-88 — Cycle-to-cycle alternation is visible in real waveforms

Median time-domain peak-height correlations (one and two cycles apart), 560 channels per anchor.

| Data | Weak | Middle | Strong |
|---|---|---|---|
| Measured | −.771 / .464 | −.932 / .864 | −.969 / .942 |
| Simulated raw | −.693 / .240 | −.805 / .588 | −.586 / −.077 |
| Simulated forward filtered | −.673 / .213 | −.782 / .554 | −.568 / −.094 |
| Simulated zero-phase filtered | −.704 / .256 | −.812 / .601 | −.593 / −.068 |

The alternation strengthens monotonically across the measured anchors, including a strong two-cycle correlation already at zero coupling (−.725 / .336). The nominal simulation gains alternation at middle but loses it at high K. The documented filter does not rectify this difference. This time-domain evidence corroborates the experimental half-frequency signature independently of narrow-band phase extraction; it does not establish a specific bifurcation. All 8,960 channel rows and 160 input hashes retained.

The next intrinsic-model test should vary the adjustable R_C parameter near its nominal value and compare uncoupled time-domain alternation and spectral shape before choosing a candidate network model. This uses no fitted graph labels.
