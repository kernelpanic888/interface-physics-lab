# IPD-152 — Independent zero-coupling calibration substantially improves intrinsic alternation
Protocol 00741f45. All 225 free simulations (75 combinations × 3 seeds) completed, 675 metric rows, 225 raw state files size/hash verified. For 280 channels of R11–R20, choose candidate exclusively on repeat1 zero-coupling lag1/2; independently evaluate repeat3.

|Mean distance in lag1/2|Value|
|---|---:|
|Selected vs training zero repeat|.01151|
|Selected vs held-out zero repeat|.03163|
|Uncalibrated typical smooth vs held-out|.20824|
|Observed repeat reproducibility floor|.02952|

Selected error lower than nominal on 277/280 channels. Held-out mean lag1/2 are −.72440/.32717, selected prediction −.71623/.32176, nominal −.77745/.52829. Mean selected candidate inter-seed SD .00368/.01108. The nonlinear relaxation factors selected are .8 (82), .9 (113), 1.0 (85); RC 54 (22), 56 (94), 58 (104), 60 (60) kΩ. Diode typical126, low81, high73. This supports a zero-observation-matched **family of models**, not component measurements or unique parameter inference.

Independent checks: held-out frequency MAE 31.52 Hz (nominal 37.54; repeat floor .143); RMS MAE .1563 V (nominal .1732; floor .0046); period CV MAE .00478 (nominal .00428; floor .00059). Those discrepancies remain large and period CV worsens. No voltage scale or coupled fit has been done.

Next: freeze the exact per-channel choices and apply the previous frequency-clock rule using selected candidate free frequency rather than shared 1130. Preserve .30 effective coupling and original ramp seeds. Test R11–R20 ascending middle independently of zero selection, compare nine overlapping IPD-147 configurations and actual waveform parity gain. No new fitting by middle or strong outcome.
