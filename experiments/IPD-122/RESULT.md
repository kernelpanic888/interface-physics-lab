# IPD-122 — Nonlinear phase transfer
Frozen protocol dab6fb5. Initial syntax error corrected before execution; no result from failed attempt. 960 folds and 665,280 predictions independently reconciled. Middle anchor:

| Target | Repeat | Horizon | Core vs amplitude median gain | Positive | Cross-mode core extra MSE | Same/cross marginal core overlap |
|---|---|---:|---:|---:|---:|---|
|Measured|1|10ms|−21.23%|1/20|204.9%|.873/.396|
|Measured|3|10ms|−18.76%|2/20|210.8%|.917/.407|
|Measured|1|30ms|−29.43%|0/20|263.8%|.873/.396|
|Measured|3|30ms|−20.25%|0/20|189.8%|.917/.407|
|Nominal|1|10ms|−6.13%|5/20|80.4%|.911/.875|
|Nominal|3|10ms|−6.11%|3/20|95.2%|.926/.877|
|Nominal|1|30ms|−12.82%|1/20|62.5%|.911/.875|
|Nominal|3|30ms|−7.88%|1/20|46.3%|.926/.877|

The degree-two expansion worsens full core-augmented predictions for both domains, unlike the linear nominal result. Cross-domain transfer fails substantially and measured test core features are frequently outside nominal marginal support. No unique mechanism follows; confounding by distribution shift and excess feature complexity remains. Next: compare cross-domain phase-history-only transfer inside shared marginal core ranges, and assess whether normalizing actual versus nominal core observables using independent prefix data improves transfer. Not a causal physical claim.
