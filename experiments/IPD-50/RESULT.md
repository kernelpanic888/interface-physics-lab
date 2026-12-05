# IPD-50 — Core and low gains survive reversing the split

Mean paired changes in D across R11–R20, relative to the raw baseline trained in the same direction.

| Split | Supplement | Weak | Middle | Strong | Middle gains |
|---|---|---:|---:|---:|---:|
| 1 → 3 | Core | -0.08084 | +0.08506 | -0.05313 | 9/10 |
| 1 → 3 | Low | -0.01847 | +0.06671 | -0.02962 | 9/10 |
| 1 → 3 | Sum | -0.02672 | +0.04059 | -0.05250 | 7/10 |
| 1 → 3 | Difference | -0.02563 | +0.01240 | -0.04929 | 7/10 |
| 3 → 1 | Core | -0.03096 | +0.05282 | -0.04947 | 8/10 |
| 3 → 1 | Low | -0.01740 | +0.04044 | -0.03580 | 8/10 |
| 3 → 1 | Sum | -0.02137 | -0.01042 | -0.05541 | 3/10 |
| 3 → 1 | Difference | -0.00672 | -0.00068 | -0.05133 | 6/10 |

Core leads in both directions. Its mean middle gain falls from .08506 to .05282 on reversing the split. Eight configurations gain in both directions, R14 changes from gain to loss, and R20 loses in both. Low also gains on average in both directions. Sum and difference lose on average in the reversed split. Every supplement reduces mean D at both endpoints in both directions.

The reverse split retains 150 fitted score and error arrays. All ranks and means were recomputed from those arrays. This uses the same two recordings in opposite roles; independence from those recordings and a physical mechanism remain unverified. Next check additional recorded repeats where present, holding the core transformation and penalty fixed.
