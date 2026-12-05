# IPD-139 — Source-informed diode coupled replay
Protocol 2581e7f. 1,008 complete three-state trajectories, all output sizes/hashes verified. No RK stage exceeds 7V in any model. Paired model mean results at middle:

| Network | Model / ref Hz | Half cosine | Core cosine | Peak parity occupancy |
|---|---|---:|---:|---:|
|R1|Measured|−.4053|see IPD-133|+.2221|
|R1|Fixed/1113|+.0545|.8837|−.0841|
|R1|Fixed/1130|−.0296|.9854|+.0027|
|R1|Typical/1113|+.5833|.9355|−.6662|
|R1|Typical/1130|+.6076|.9926|−.6316|
|R1|Low-V/1130|+.7078|.9921|−.7377|
|R1|High-V/1130|+.6348|.9927|−.6588|
|R11|Measured|−.3215|see IPD-133|+.1812|
|R11|Fixed/1113|−.0923|.8960|−.0299|
|R11|Fixed/1130|−.0073|.9851|−.0197|
|R11|Typical/1113|+.1737|.9349|−.1994|
|R11|Typical/1130|+.2314|.9939|−.2409|
|R11|Low-V/1130|+.2016|.9936|−.2079|
|R11|High-V/1130|+.2030|.9942|−.2090|

Despite improved uncoupled alternation, all smooth variants worsen middle opposition; strong remains overly aligned. Calibrated smooth law produces negative half cosine at weak (typical R1/R11 −.2098/−.1581), but not at middle. Clock controls show sign failure not attributable only to 1130 reference change. The observed parent-driven model is insufficient. No model selected; no remaining-18-network replay warranted for these failed models. Physical cause remains open.

Next: independent effective coupling calibration using only weak/strong core observables, then frozen middle holdout to distinguish a shift in synchronization scale from missing dynamics. Use source-informed typical law and fixed reference controls (no choosing via middle phase). Static gain correction estimated in IPD-136 is much smaller than broad exploratory scale factors; treat any larger inferred scale as discrepancy, not measured potentiometer law.
