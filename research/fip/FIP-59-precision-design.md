# Which measurements limit the FIP-58 contrast?

14 of the 409 circuits enter the initial fingerprints. Their combined weights contribute 96.42% of the squared distribution-free confidence radius for the mean projected change. This quantity measures precision of a bound under independent shots, not observed physical noise. Summing the two groups reproduces the archived radius to floating point precision.

| Count multiplier | Radius, initial circuits only | Radius, all circuits |
|---:|---:|---:|
|1|0.07679|0.07679|
|2|0.05526|0.05430|
|4|0.04041|0.03840|
|8|0.03036|0.02715|

Keeping the target counts fixed, five times the baseline counts (22,960 initial shots total, an increase of 18,368) is the smallest integer multiplier to put the planned interval inside ±0.05 **if the new point estimate matches the archived −0.01090**. A fresh replication would also need target shots. Collect time-stamped interleaved baseline and target circuits, with randomized order within blocks, to evaluate temporal drift. Reusing an old baseline or simply pooling across drift could mask change.

This is a precision design using the FIP-58 archive. It supplies neither fresh evidence of equivalence nor a test of every individual separation. Code and machine-readable design accompany the report.
