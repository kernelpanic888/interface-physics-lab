# IPD-131 — Alternating-frequency gain decomposition
Frozen protocol f611b31. 240 fits; all numerator/denominator and independent direct pooled-gain sums reconciled. Median fitted and independent opposite-repeat direct gains:

| Index | Mode | Train repeat | N | D | Formal H | Direct median block gain | Direct pooled gain | Negative N / H / pooled |
|---|---|---:|---:|---:|---:|---:|---:|---|
|5|Measured|1|-.0042|.2674|-.0155|-.0113|-.0198|16/16/14|
|5|Measured|3|-.0035|.2651|-.0128|-.0279|-.0317|16/16/15|
|20|Measured|1|-.0282|.1947|-.1438|-.1368|-.1657|20/20/20|
|20|Measured|3|-.0350|.1925|-.1819|-.1117|-.1340|20/20/20|
|20|Nominal raw|1|.0013|.1315|.0099|.0980|.0345|7/7/6|
|20|Nominal raw|3|.0025|.1348|.0184|.0636|.0241|7/7/5|
|95|Measured|1|-.0010|.0228|-.1728|.5202|.0494|13/13/8|
|95|Measured|3|-.0018|.0243|-.0954|.6955|.1785|14/14/6|

Middle measured fits stable and D positive in all twenty networks at both repeats. Negative fitted alternating gain is carried by the drive numerator, not denominator sign; direct independent pooled gain agrees in all twenty. Nominal middle numerator is positive in 13/20 per repeat, pooled direct positive in 14/20 and 15/20. Weak negative gains small. Strong measured surrogate still fails; nominal unstable fits retained. This is evidence for an effective sign inversion in an observational cycle-domain response, NOT causal circuit transfer: latent state, feedback, model order, mapping and calibration can affect coefficients. Physical origin remains open.

Next: assess order and regularization sensitivity of the alternating numerator with independent repeat evaluation, and compare to direct parity gains; then investigate physical model variants capable of reproducing the robust sign, rather than interpreting regression coefficients causally.
