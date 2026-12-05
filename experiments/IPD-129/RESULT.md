# IPD-129 — Cycle-level alternating response
Frozen protocol 17f7f7d. 480 cross-repeat/source-domain folds. Counts reconciled against compressed feature archive. Middle network medians:

| Target mode | Repeat | MSE gain adding past parent | Positive networks | Observed dot | Leaf history prediction dot | Parent-augmented dot | Other-domain augmented dot |
|---|---:|---:|---:|---:|---:|---:|---:|
|Measured|1|.62%|20/20|-.0876|-.0728|-.1087|-.0816|
|Measured|3|.93%|19/20|-.1180|-.1008|-.1239|-.1056|
|Nominal|1|.11%|15/20|.0244|.0221|.0281|-.0113|
|Nominal|3|.24%|18/20|.0410|.0355|.0396|-.0003|

The measured negative dot mostly survives prediction by past leaf alone; parent history adds small but repeatable error reduction. Nominal-to-measured full-model extra MSE is 6.11% and 6.08%, and its predicted dot is negative on measured inputs. This means the observed state history accounts for much of the signed prediction, not that nominal autonomous dynamics recreate real residence. One-step scores are observational, not a recovery of a physical return map; feedback, latent states and provisional topology remain. No causal claim. Next: free-running cycle-domain recurrence under identical recorded parent drive, initializing from observed prefix only and checking held-out long-window parity occupancy; compare with one-step fit to separate state-history dependence from model-generated persistence.
