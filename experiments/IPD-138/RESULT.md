# IPD-138 — Current-dependent diode activation
Protocol 5d06296. Manufacturer 25°C curve visually verified and read from local PDF render; five approximate points, fit Is=5.8863 nA and s=50.8589 mV. KCL root residual <1e-12 A over full lookup grid. 24 complete raw state trajectories, all hashes/size verified, 72 metric rows; no coupled fitting. At 64 substeps:

| Activation | Output filter | Peak Hz | RMS V | Peak lag1 | Peak lag2 |
|---|---|---:|---:|---:|---:|
|Fixed .7V|Raw|1114|1.8907|−.5483|−.2079|
|Typical curve|Raw|1130|1.5728|−.7737|+.5210|
|Typical curve|Forward|1130|1.4489|−.7588|+.5017|
|Typical curve|Zero-phase|1130|1.3375|−.7975|+.5477|
|Shift −.03V|Raw|1130|1.5400|−.7865|+.5462|
|Shift +.03V|Raw|1130|1.6037|−.7637|+.4859|

Measured zero-index peak-lag medians −.72508/+.33639 (IPD-88). All smooth variants recover the positive two-cycle correlation that the fixed .7V circuit misses, and reduce nominal frequency/RMS discrepancy (without perfect agreement). Typical lag2 overshoots actual median. This is a **candidate physical-model improvement calibrated from independent manufacturer information**, not actual diode identification, measured temperature or a demonstration of the middle effect. Measured diode brand/model parameters, other components and mapping remain unknown. Actual graph readbacks are typical, not guaranteed.

Next: freeze all three smooth-law variants and original reference before replay of observed parent on R1/R11 across 5,20,95. Time ratio from each leaf's zero peak / corresponding simulated free typical 64-step peak (1130 for each variant). Evaluate half phase and peak parity with existing metrics, same two seeds and 64 substeps. Compare coupled behavior before any parameter adjustment; if improvement, validate all remaining graphs without selecting variant on middle.
