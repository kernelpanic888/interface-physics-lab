# IPD-149 — Coupling path effect survives matched seeds and elapsed time
Protocol edcb6a6; all 36 21-window constant-gain trajectories finished. All 756 raw records and 36 state tables verified (792 hashes). Exact same initial states, model, clocks, sample windows and duration as ascending IPD-147. Only the gain path differs.

|Metric at equal elapsed time|Constant .06|Ascending 0 → .06|
|---|---:|---:|
|Mean signed half graph margin|+.06581|−.15478|
|Negative margin graphs|4/18|17/18|
|Negative margin repeats|11/36|31/36|
|Mean leaf half cosine|−.85791|−.95309|
|Mean core order|.77974|.78309|
|Mean leaf core cosine|.91344|.91262|
|Mean D|.53407|.50886|

Ascending minus constant signed graph margin is negative in 16/18 graphs and 32/36 repeats, mean −.22059. Constant first-window margin is +.08065 (4/18 negative) and D .53023, versus +.06581 and .53407 after matched duration: merely waiting does not reproduce the ramp result. Core order and leaf core cosine means change little. The paired D is lower with ascent in only 10/18 graphs, a substantially weaker endpoint than the phase margin.

This is a causal counterfactual **within the specified simulation**: the coupling schedule changes the signed phase organization at the same final gain and age. It does not demonstrate that the actual physical circuit has this mechanism, nor that the graph phase change alone causes the D change. The simulated leaf opposition remains much stronger than experimental records. Continue IPD-148 full strong anchor; then test whether exchanging phase organization alone transfers the D effect in matched simulated traces, without changing the core or per-channel spectral amplitude. Actual hardware causal claims require independent calibration and/or direct intervention.
