# IPD-124 — Core response under identical parent drive
Frozen protocol 04077a4. 2,520 complex-transfer record rows. Evaluation-fit residual energy is no larger than prefix-fit residual for every record. 120 overlap rows from IPD-121 feature matrix.

Median measured coverage of nominal opposite-repeat core marginals at index20: cosine .440, sine .431, leaf log amplitude .989, parent log amplitude .977; all 12 features .169. Removing either one of cosine/sine alone scarcely improves coverage, because they encode the same angle. Core phase, not normalized amplitude, is the main core mismatch.

| Index | Mode | Evaluation gain | Absolute evaluation phase (rad) | Prefix-fit error | Evaluation-fit error |
|---|---|---:|---:|---:|---:|
|5|Measured|.5562|1.2357|.9125|.6695|
|5|Nominal|.7415|.3783|.5091|.3683|
|20|Measured|.9473|.3563|.0014|.0010|
|20|Nominal|.9731|.3681|.0039|.0032|
|95|Measured|.9400|.1879|<.0001|<.0001|
|95|Nominal|.9639|.0505|<.0001|<.0001|

At middle, core complex transfer is very stable within each record in both measured and nominal responses; absolute median phase and gains are close, but phase distribution differs. A narrow marginal range can amplify small differences. Strong anchor phase error also large despite tight within-record fit. This motivates prefix-derived complex core alignment as a measurement-model diagnostic; it does not correct half-frequency dynamics or establish physical causation. Retain signed per-record values.

Next: use only .1–.2 s prefix to estimate per-leaf relative core coefficient, compare centered relative core phase features across real/nominal in remainder and test cross-repeat transfer. If this resolves support mismatch without residence mismatch, the physics remains elsewhere.
