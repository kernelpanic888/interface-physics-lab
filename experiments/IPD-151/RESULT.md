# IPD-151 — History restores alternating gain sign but badly overstates magnitude
Protocol bbc580a2. All 504 simulated leaf-record extractions nonempty (358,098 valid feature rows); 1,620 fits, 36 folds × 15 configurations × 3 domains. All 15 order/ridge settings in every domain have negative numerator, formal H and independently calculated direct parity gain in all 36 folds, and stable recurrence.

|Order4 / ridge1 median|Measured|Ascending model|Constant model|
|---|---:|---:|---:|
|N|−.02969|−1.10351|−.88857|
|Denominator|.19478|1.17022|.91720|
|Formal H|−.14828|−.94361|−.94063|
|Direct gain|−.13751|−.94279|−.93938|
|MSE improvement|.73%|38.11%|3.61%|

Across all 15 settings, measured H median −.1272…−.1516, ascending −.9186…−.9440, constant −.9114…−.9415. The newer smooth diode model reproduces the sign missing from nominal IPD-132, but the magnitude is over six times too large and is not specific to ascending history. Thus matching the graph-level signature and the negative sign is insufficient: real leaf cycle response remains markedly weaker. No observational coefficient is interpreted as causal transfer.

Next: independently constrain intrinsic circuit response from zero-coupling waveform statistics, testing the adjustable RC and the nonlinear relaxation rate jointly with smooth diode curves. Select on zero records only, report held-out zero repeat discrepancy before any coupled simulation. A nominal tolerance sweep is sensitivity, not measured hardware calibration.
