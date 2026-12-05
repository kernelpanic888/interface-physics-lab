# IPD-43 — Equal column variance narrows the middle difference
Mean D deltas after standardizing supplemental predictors on training:
| Feature | Weak | Middle | Strong | Middle gains |
|---|---:|---:|---:|---:|
| Core | −.08466 | +.02835 | +.01025 | 7/10 |
| Low | −.00764 | +.06388 | −.07492 | 9/10 |
| Sum | −.04075 | +.03060 | +.01380 | 7/10 |
| Difference | −.05242 | +.07548 | +.00931 | 9/10 |

Difference remains highest by mean middle D, but its advantage over low narrows from .03358 to .01160. Low-only normalization improves its mean middle result while making strong-regime D worse, with seven losses below −.02. Thus column scale matters. Matching marginal variance leaves differences in the correlation and conditioning of the fitted features. No physical or prospective generalization follows. All 30 baselines replayed; all 150 aggregates verified and unit training variance checked.
