# IPD-22 — Equal-power frequency translation preserves middle degradation

Mean changes in D relative to the core alone at the middle anchor (index 20):

| Forecast settings | 250–499 Hz | 500–749 Hz | 750–999 Hz |
|---|---:|---:|---:|
| Horizon 1, gap 1 | −.262 | −.257 | −.252 |
| Horizon 3, gap 1 | −.108 | −.113 | −.114 |
| Horizon 1, gap 3 | −.194 | −.213 | −.227 |

At the default forecast settings, all three placements lowered middle D in every network. All placements increased mean D at both endpoints: weak +.070 to +.106, strong +.086 to +.100. At longer horizon the middle penalty was smaller and occurred in three of four networks for each placement. Increasing feature spacing alone preserved the middle penalty in four of four, while reversing the mean direction at the weak anchor. All comparisons use the same coefficient arrays translated within each recording, with fixed per-channel energy by anchor. Power and coefficient structure can differ across anchors. The experiment weakens a requirement for the narrow native placement at 500–749 Hz, but does not establish that arbitrary same-power signals produce the effect. It also shows dependence on predictor timing. A physical mechanism and channel ordering remain open.

Verified 144 means against retained ranks, eight native and core middle baselines against IPD-21, and four score matrices and ranks with independent direct-residual SVD. No R15+ was used.
