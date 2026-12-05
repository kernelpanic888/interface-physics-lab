# IPD-172 — Calibrated path effect persists for 30 seconds at identical gain
All36 constant-gain continuations completed, 144 fixed retained voltage records and36 full 30-row state tables (180 SHA-256 verified). Same model, clocks, elapsed prior age and final .06 gain; only earlier coupling path differed.

|Hold window after initial .5s burn|Ascending phase margin|Constant phase margin|Ascending D|Constant D|Ascending lower phase margin|
|---|---:|---:|---:|---:|---:|
|1st second|−.20915|−.06156|.48220|.53571|9/9|
|10th|−.21820|−.04946|.48608|.50393|8/9|
|20th|−.21556|−.06962|.49345|.51385|9/9|
|30th|−.21309|−.06757|.46576|.53273|7/9|

Frozen persistence criterion passes (majority at all three later checkpoints), and mean D lower after ascent at every checkpoint. Core order at 30th second .78688/.78843 and half second .75844/.75671 are nearly identical. Thus earlier path persists in the spatial graph association despite similar overall core and two-phase concentration. This supplies finite-time evidence for path-conditioned organization in this calibrated model, not proof of asymptotic multistability or actual real hardware causation.

Next quantify whether the same pairwise phase-group assignment persists through the checkpoints, rather than only similar ensemble cut statistics; then evaluate smooth-law orbit stability tests and the hardware discriminator.
