# IPD-127 — Independent cycle-resolved check
Protocol 0df1a2f. 5,040 metric-record rows, all valid bounds verified. Median 67 blocks per record, median valid cycle fraction 1.0 at all anchors. Opposed-minus-aligned fraction uses signed normalized dot of 12 successive raw peak (or range) differences, not half-band analytic phase.

| Index | Measure | Repeat | Measured median | Nominal median | Paired median difference | Positive networks |
|---|---|---:|---:|---:|---:|---:|
|5|Peak|1|-.007|.000|-.004|8/20|
|5|Peak|3|-.007|-.004|-.007|9/20|
|20|Peak|1|.082|.004|.090|20/20|
|20|Peak|3|.090|-.034|.131|20/20|
|20|Range|1|.104|.011|.101|19/20|
|20|Range|3|.111|-.030|.134|20/20|
|95|Peak|1|-.769|-1.000|.231|16/20|
|95|Peak|3|-.530|-1.000|.463|17/20|

Middle discrepancy survives an independent waveform-based criterion. The signed global peak-difference dot also differs (measured -.084/-.092 vs nominal .009/.050). Strong measured is mostly aligned but less uniformly than nominal. Peak differences can include nonalternating fluctuations, quantization and variation within cycles; this is not a proof of period-two orbit stability. All rows and both waveform statistics retained. Channel map remains provisional. Physical cause remains unestablished.

Next: isolate alternating versus nonalternating cycle variation with explicit parity demodulation and compare raw peak/range signs under alternative parent cycle boundary shifts. This tests waveform robustness before using cycle-level dynamics to test mechanisms.
