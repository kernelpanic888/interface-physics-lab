# IPD-153 — Zero-calibrated model attenuates excessive alternating response and retains middle signature
Frozen protocol 96ca073f; 20 full-feedback ascending trajectories (R11–R20, repeats1/3), 420 voltage records and 20 state tables verified by SHA-256. All 140 cycle-record extractions nonempty; 600 fits. Compare nine common layouts R12–R20, 18 folds; R11 also tested.

|Order4 / ridge1 median|Measured|Prior ascending|Prior constant|Zero-calibrated ascending|
|---|---:|---:|---:|---:|
|Formal H|−.14164|−.94438|−.94571|−.47357|
|Direct parity gain|−.13483|−.94411|−.94601|−.47320|
|Held-out MSE gain|.63%|41.79%|4.09%|3.55%|

All 15 settings retain negative H and direct gain for every calibrated fold. Both the median formal and direct magnitudes approach the observed value substantially, though still exceed it by over threefold. All nine common layouts have D20<D5 and negative mean signed graph margin20; R11 does too. This passes the frozen gate. The change was selected from zero-coupling recordings only, with no new coupled outcome selection. Frequency clocks are estimated transforms, not measured circuit parameters. Nonlinear relaxation/RC/diode selections are jointly changed, so cannot attribute the improvement to one component or heterogeneity.

Next: as required by frozen gate, continue the exact saved states through index95, preserving all settings and compare full joint signature. Then separate homogeneous intrinsic parameter shift from node-specific heterogeneity at equal gain/history.
