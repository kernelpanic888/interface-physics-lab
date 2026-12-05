# IPD-130 — Free-running empirical recurrence
Frozen protocol 402e415. 5,040 segments, 3,574,824 evaluated cycle samples across two source modes; 52 failed rollouts retained (strong nominal source). Counts reconciled. At middle, network medians:

| Target | Repeat | Source | Observed dot | Predicted dot | Observed parity occupancy | Predicted parity occupancy | Median MSE |
|---|---:|---|---:|---:|---:|---:|---:|
|Measured|1|Measured|-.0784|-.9246|.0932|.9831|.9985|
|Measured|3|Measured|-.0934|-.8843|.1186|.9831|.9787|
|Measured|1|Nominal|-.0784|.3842|.0932|-.7288|.9972|
|Measured|3|Nominal|-.0934|.2439|.1186|-.5593|.9866|

The learned measured-domain linear recurrence generates a strongly opposed response to the same drive even without observed leaf history replenishment; nominal-trained recurrence instead generates mostly aligned response. However the magnitude of occupancy is dramatically overstated, MSE remains near normalized signal energy, and strong measured-trained recurrence generates the wrong sign. Therefore it is NOT a validated physical mechanism or realistic autonomous model. Middle median recurrence spectral radius .8435/.8451 measured, .8246/.8238 nominal; initial leaf history decays in these fitted aggregate models. All failures retained and no causal conclusion.

Next: inspect fitted recurrence's alternating-frequency transfer gain directly (z=-1); compare with measured data using independent cycle windows and quantify whether differing sign is carried by numerator of drive response or denominator of leaf history.
