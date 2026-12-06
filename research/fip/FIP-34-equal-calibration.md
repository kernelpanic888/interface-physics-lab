# FIP-34 · Forecasts from the same calibration words
Each method saw only 40 calibration words at archive delay 500. The targets were 52 other words at each of 38 larger delays in the same single-qubit archive (Zenodo 5146074). No outcomes from those words entered any fit. The composition model additionally assumes a four-dimensional linear state and reusable gate maps. Edit distance instead assumes similarity of gate strings predicts similarity of outcomes.

| RMS error | Composition | Nearest calibration words | Calibration mean |
|---|---:|---:|---:|
| Outcome-zero probability | .04255 | .35830 | .27136 |
| Six order contrasts | .03013 | .46361 | .37974 |

Composition beat the nearest-word model for 43/52 words by within-word RMSE. One of its 52 probability forecasts lay outside [0,1] and was scored unaltered. The JSON stores all donors, predictions, measurements and paired contrasts. The script checks the archive digest and independently verifies its frozen forecasts against FIP-07. The nearest-word control itself performed worse than the constant. This is retrospective evidence of predictive utility for this representation. It does not show that the representation is uniquely determined or derive an admissible gate set or physical conserved quantity. The observed performance across delays is not independent hardware replication.
