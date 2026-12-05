# IPD-47 — Improving forecasts and improving edge ranks are distinct

Middle-anchor averages across R11–R20, ridge .01. The swap contributions add to the rank change. Ratios divide full-model MSE by the raw baseline MSE, geometrically across channels and then averaged across configurations.

| Supplement after projection | Normalization | Change in D | Full-error term | Deletion-error term | MSE ratio |
|---|---|---:|---:|---:|---:|
| Core | Unit variance | +.09876 | +.04323 | +.05554 | .62163 |
| Core | Whitening | +.08506 | +.03073 | +.05433 | .48618 |
| Low | Whitening | +.06671 | +.04667 | +.02005 | 1.50217 |
| Difference | Whitening | +.01240 | +.00780 | +.00459 | .79208 |

Core's projected, whitened features improve both forecast error and edge discrimination. For this transform the deletion-error term accounts for .05433 of the .08506 rank improvement under the symmetric swap attribution, and the deletion-only score margin increases by .02817. Low's rank improvement coexists with increased full-model MSE. Difference reduces full-model MSE while producing little rank improvement. The full-error attribution measures how the error denominators affect pair ranks; its sign need not track the aggregate MSE ratio.

Reconstructed all 510 score matrices and verified their ranks and attribution sums. The hybrids are algebraic swaps on held-out errors, with no causal interpretation. Next check whether the projected core's deletion-margin gain is concentrated among particular shared-node alternatives or is distributed across configurations and pairs.
