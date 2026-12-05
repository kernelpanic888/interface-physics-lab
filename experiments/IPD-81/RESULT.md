# IPD-81 — The nominal inactive-branch equation does not match measured waveforms

Median held-out relative residual norm across channels, with the same polarity, affine/time calibration and proxy gate as IPD-80.

| Data | Window | Nominal error | Shared fitted error | Channel fitted error |
|---|---:|---:|---:|---:|
| Measured | 9 | .227705 | .153767 | .150424 |
| Measured | 13 | .221963 | .134852 | .133718 |
| Simulated | 9 | .000878 | .000556 | .000556 |
| Simulated | 13 | .000590 | .000589 | .000589 |

In measured data the estimated real root changes materially between stencils (shared median −4677 vs −1938 per second); the nominal value is −10000. In simulation the roots are close to nominal. Channel-specific fits offer little incremental median held-out benefit. The discrepancy remains after affine/time calibration and graph-independent fitting. A fitted homogeneous relation is not a validated physical model; derivative noise, gate errors and unmodeled acquisition can explain part of the residual.

Retained 8,400 channel/fit/evaluation rows with coefficients, root summaries and 50 input hashes. Next test a weak integral form of the same differential equation, moving derivatives onto compact smooth test functions to reduce numerical differentiation of measurements. Compare against simulated controls at multiple fixed integration widths and retain all errors.
