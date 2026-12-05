# IPD-115 — Pre-transition envelope diagnostic
Protocol eb3b743. Run completed; 4200 record rows, 21,790 switch counts, 65,370 event-lag rows (verified). At the middle anchor, eligible measured comparisons number 1327/1983, 1221/1983 and 1101/1983 for lags 1, 2 and 3. Median ratios to same-state nonswitch blocks:

| Index | Mode | lag blocks | leaf amplitude | parent amplitude | relative angular rotation |
|---|---|---:|---:|---:|---:|
|5|Measured|3|1.000|.970|.988|
|20|Measured|1|1.001|.998|1.052|
|20|Measured|2|.923|.997|1.110|
|20|Measured|3|.860|.998|1.190|
|20|Nominal raw|1|.956|.998|1.099|
|20|Nominal raw|2|.904|.999|1.198|
|20|Nominal raw|3|.825|.999|1.354|
|95|Measured|3|.990|.993|1.036|

The middle pre-transition signature is shared by nominal raw responses, despite their failure to reproduce opposite-phase residence. Thus low local half-band envelope and increased angular rotation are not sufficient to explain the measured duration imbalance. Values are pooled dependent comparisons with changing eligibility by lag. Offline center and state labels use future data; additionally the zero-phase nominal input is itself noncausal, so its envelope is not a causal test. Filter lag and amplitude-phase coupling complicate temporal interpretation. No physical causal claim.

Next: compare directional asymmetry in state-conditioned local amplitude and rotation, including blocks away from switches, rather than treating all switches together.
