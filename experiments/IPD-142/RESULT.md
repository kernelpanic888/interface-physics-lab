# IPD-142 — Full feedback network comparison
Protocol becdc0c. 396 complete raw simulations (360 at32,36 refinement64), all sizes/hashes verified. 516 phase rows including measured; 258 D/rank files reconciled. Primary32-step group means:

| Model | D weak/middle/strong | Half graph margin weak/middle/strong | Middle leaf half cosine | D middle below both | Middle negative & strong positive margin |
|---|---|---|---:|---:|---:|
|Measured|.7785/.4833/.6904|−.0388/−.1433/+.3415|−.3281|20/20|20/20|
|Nominal|.8661/.7519/.8189|+.0237/+.2526/+.1285|−.0209|16/20|0/20|
|Fixed .75|.8539/.7312/.8863|+.0168/+.2288/+.2101|+.0868|20/20|0/20|
|Smooth .50|.6830/.6103/.8511|−.1802/+.2492/+.0968|−.1015|14/20|0/20|

All three simulated variants have **positive** signed middle graph margin in every network. Fixed .75 reproduces D contrast but not phase reversal; smooth .50 improves middle D magnitude yet fails the physical phase pattern. R1/R11 64-step refinement leaves middle graph margin positive for every model (D and some other margins numerically variable). The previously positive forced-leaf result cannot be regarded as full-network reproduction. Source-phase observation and mapping remain provisional; independently started anchors do not reproduce the continuous acquisition ramp. The model mechanism is insufficient.

Next: run the exact frozen variants with a continuous ascending index schedule and preserved state between records (source 0.5s transient +1s record per setting) on R1/R11; no tuning. Save 5/20/95 and intermediate state summaries. This checks the remaining preparation-history explanation before additional parameter hypotheses.
