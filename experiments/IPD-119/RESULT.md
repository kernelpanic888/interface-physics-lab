# IPD-119 — Causal-envelope cross-repeat drift
Frozen protocol 7ada1a3. 171,360 block rows and held-out predictions; 240 folds, MSE independently reconciled. Median relative MSE improvement from phase terms, count positive, standardized cosine coefficient median and count negative:

| Index | Mode | Test repeat | Improved | Median improvement | Cosine coefficient | Negative |
|---|---|---|---:|---:|---:|---:|
|5|Measured|1|6/20|-.0041|-.0110|14/20|
|5|Measured|3|4/20|-.0035|-.0069|11/20|
|20|Measured|1|18/20|.0321|-.1250|20/20|
|20|Measured|3|17/20|.0305|-.1558|20/20|
|20|Raw|1|20/20|.0721|-.3636|20/20|
|20|Raw|3|19/20|.0574|-.3742|20/20|
|95|Measured|1|11/20|.0100|-.0041|15/20|
|95|Measured|3|11/20|.0124|-.0034|13/20|

At index20 measured median opposed-minus-aligned residual before phase adjustment .142/.1873, after .0356/.0531. Raw nominal residual -.0122/-.0275 before, -.0102/-.0262 after. The causal envelope phase improves measured middle prediction across repeats, but the direction of fitted cosine coefficient is identical in measured and nominal (negative, stronger in nominal). Thus the preceding IPD-118 sign reversal is method-dependent; cannot identify opposite physical amplitude drift. Fixed-frequency one-sided filtering avoids future samples in the feature extraction, but delay, unobserved state and prior global calibration remain; regression is not a physical intervention. All negative results retained.

Next: distinguish phase-estimator/filter sensitivity from dynamical effects via frequency/bandwidth sensitivity and cross-repeat prediction of phase residence, not merely amplitude.
