# IPD-121 — Prospective relative half-phase prediction
Frozen protocol cc39b7a. 166,320 feature rows, 332,640 predictions across two horizons, 480 folds independently reconciled. Percentage MSE improvement (network median, count positive) against immediately preceding model at middle anchor:

| Mode | Test repeat | Horizon | History vs persistence | Amplitude vs history | Core vs amplitude |
|---|---|---:|---|---|---|
|Measured|1|10 ms|16.45%,20/20|0.00%,10/20|-0.26%,7/20|
|Measured|3|10 ms|16.21%,20/20|-0.14%,9/20|0.51%,10/20|
|Measured|1|30 ms|37.95%,20/20|-0.65%,8/20|-0.19%,9/20|
|Measured|3|30 ms|36.20%,20/20|-0.85%,6/20|-0.21%,7/20|
|Nominal raw|1|10 ms|19.88%,20/20|-0.16%,7/20|10.58%,19/20|
|Nominal raw|3|10 ms|20.24%,20/20|0.14%,11/20|7.56%,15/20|
|Nominal raw|1|30 ms|38.93%,20/20|-0.89%,2/20|3.99%,15/20|
|Nominal raw|3|30 ms|37.87%,20/20|-0.77%,2/20|2.13%,13/20|

Past half-phase improves prediction in both models. Added envelope amplitude does not robustly improve either; added core features improve nominal but not measured. This is a discriminating negative result for these linear predictive features, not proof of independence or absence of physical coupling. All weak/strong results retained; strong persistence is often hard to beat. The measured dynamics cannot yet be explained by the nominal simulation. Mapping and hidden states remain unresolved.

Next: assess out-of-repeat transfer of a nonlinear relative half-phase transition model with core conditioning, and whether the nominal-only improvement is due to an observable amplitude/phase distribution mismatch.
