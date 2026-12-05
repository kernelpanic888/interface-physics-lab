# IPD-155 — Common nonlinear relaxation shift outperforms node-specific and permuted calibration at middle
Protocol 09d9fa71. 36 complete trajectories × 21 settings, 756 voltage records +36 state tables, all 792 hashes verified. 252 cycle record extractions nonempty, 810 fits. Frozen pooled zero lag target (−.72148,.31969) chooses typical diode, RC58kΩ, nonlinear relaxation factor .9 (lag1/2 −.72459/.33024; free peak1136 Hz). Thus relative to original smooth model, only the nonlinear relaxation rate and its independent frequency clock normalization change.

|Nine common layouts R12–R20|Measured|Prior smooth|Node-specific|Permuted|Pooled homogeneous|
|---|---:|---:|---:|---:|---:|
|Mean D5|.79926|.72649|.77745|.77126|.79788|
|Mean D20|.47961|.51280|.51872|.50631|.47377|
|Mean half margin20|−.16814|−.18102|−.20922|−.15721|−.21537|
|Mean leaf half cosine20|−.30676|−.97470|−.59928|−.58964|−.41233|
|Median H order4/ridge1|−.14164|−.94438|−.47357|−.45252|−.24094|
|Median direct gain|−.13483|−.94411|−.47320|−.44820|−.23380|

Both new arms preserve D20<D5 and negative mean phase margin in 9/9. All 15 settings retain negative formal/direct gain in all18 folds. The pooled homogeneous relaxation shift is *closer to observed* on middle D, leaf phase and alternating gain than either heterogeneous assignment. The permuted parameter tuple means are similar to node-specific, so specificity of that assignment is not demonstrated. Homogeneous H remains about 1.7 times measured, and the graph margin is too negative. No actual C3 measurement or actual gain calibration; this result isolates a candidate common intrinsic effect in the specified model, with clock normalization not independently separated.

Next: continue the frozen homogeneous .9 exact states through 95. Test matched-duration constant .9 control (same seed and time) to see whether the recovered signature still requires ascending history. Evaluate old-vs-new relaxation with matched clock normalization as a separate causal model check.
