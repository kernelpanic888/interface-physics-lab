# A four-setting experiment can discriminate finite-pulse timing predictions

At free delay T=.35 microseconds, compare pulse durations .025 and .10 microseconds, each with independently calibrated detuning -0.5 and +0.5 radians per microsecond. The second pulse's phase is pi/2; the ideal drive area is pi/2 in both durations. With a stable positive probability visibility V=.8, define C=(p_long(-h)-p_long(+h))-(p_short(-h)-p_short(+h)). Use the exact finite-detuning simulations for the two dynamical envelopes and the phenomenological command-spacing sinusoid.

| Model | Contrast (percentage points) |
|---|---:|
| Command spacing | 2.936245 |
| Gaussian | 3.378486 |
| Rectangle | 3.731355 |

Adjacent decision thresholds are 3.157366 and 3.554921 percentage points. The smallest half-gap is 0.176435 points. Under the three exact model alternatives, nearest-contrast classification succeeds if total absolute contrast error is less than that half-gap. Four independent equal-N cells with signed mean weights of magnitude one give Hoeffding P(|C_hat-C|>=epsilon) <= 2 exp(-N epsilon²/2). At 95% coverage, this gives 2,370,047 shots per cell (9,480,188 in total) under the ideal assumptions. If half the half-gap is reserved for bounded systematic contrast error (0.088217 points), require 9,480,187 per cell, total 37,920,748. These conservative sufficient counts exclude calibration and reference controls. They do not imply such counts are optimal or that this accuracy is experimentally attainable.

A changing bias-to-detuning conversion, visibility, imperfect pulse areas or duration-dependent readout can shift the predicted contrasts. The common timing-offset cancellation is exact in the linear phase slope limit; the finite-detuning score itself is evaluated under the specified T and does not automatically eliminate unknown offsets. Independently calibrate realized detuning, pulse areas, phase, readout and visibility, interleave all settings, and retain a raw command and time log. Compare all model predictions and uncertainty intervals; a value outside all model tolerances should not be forced into a nearest-model claim. No independent duration intervention data have been obtained.

Reproduce timing_intervention.py; all four probabilities, numerical convergence checks and the shot plan are in timing_intervention.json. This is a prospective synthetic design, not experimental evidence.
