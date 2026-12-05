# IPD-82 — Weak integration reduces measured residual but not the model mismatch

Median held-out relative residual across channels.

| Data | Window | Nominal error | Shared fitted error | Channel fitted error |
|---|---:|---:|---:|---:|
| Measured | 9 | .217610 | .134131 | .131583 |
| Measured | 13 | .204297 | .110075 | .108693 |
| Measured | 17 | .203794 | .089582 | .088804 |
| Simulated | 9 | .000701 | .000443 | .000444 |
| Simulated | 13 | .000408 | .000397 | .000397 |
| Simulated | 17 | .000398 | .000397 | .000400 |

The weak integral form reduces residuals relative to direct differentiation. Measured shared-fit real roots still depend strongly on window (median −4810, −2941, −1483 per second), unlike simulated estimates close to the nominal −10000. Integration therefore does not validate the nominal intrinsic model for the real acquisition. Wider windows also change gate coverage. All polynomial moment checks passed; 12,600 rows and 50 input hashes retained.

The experimental source describes gradually increasing the digital potentiometer index after an initial transient, whereas IPD-72 resets its simulated state independently at each K. Next test continuous ascending coupling ramps using the nominal model and source timing, and compare their half-phase margin and D curves with the reset-based simulation and the experimental sweep. This addresses a physical history-dependence hypothesis independently of the unsuccessful inverse calibration.
