# Which phase command can test the angle between the two drives?

Shifting both drive phases together is invisible in this model. Every word W becomes Z(d) W Z(-d), where Z(d) is a rotation about the readout axis. The first and last Z rotations preserve the preparation and the readout probabilities, so this statement holds at every angle and every word length. Tilting only Y leaves X fixed and breaks that cancellation in mixed words. This is a measurement symmetry with specified boundaries: a different preparation or readout can make a common phase visible. The algebra establishes a probability invariant under the stated operation, without imposing conservation of the probability as a design constraint.

With a calibrated positive readout gain of 0.8 the following weighted-probability shifts relative to zero are predicted, in percentage points.

| Word length | Y at -0.3 degrees | Y at +0.3 degrees | Planned shots across three arms |
|---|---:|---:|---:|
| 19 | -0.4132 | +0.4242 | 2,275,808 |
| 10 | -0.4172 | +0.4205 | 5,978,088 |

Four two-sided tests compare the signed arms with the measured zero reference on each probe. Under independent stationary binary trials the weighted Hoeffding factor for either difference is V = sum of w²(1/N_signed + 1/N_zero). Reject a zero difference when its absolute estimate exceeds sqrt(V log(160)/2). At the planned alternatives the one-sided miss bound is at most 0.05 per test. Union bounds give at most 5% familywise false alarm and at least 80% probability all four comparisons detect the predicted signs. Reusing the zero reference is compatible with these union bounds. Minimizing 2N_signed + N_zero at fixed inverse-count sum gives N_zero/N_signed = sqrt(2) before rounding. The resulting 8,253,896 shots cover these four comparisons only. Calibration, a common-shift control and drift monitoring require additional shots. FIP-103 used an exact theoretical zero and a different error allocation.

Before collecting outcomes, verify the phase convention using an independent phase reference, determine the readout gain and sign, and confirm the controller shifts Y pulses alone. Log realized commands and timestamps. Interleave arms and probes; balance mean acquisition times for each arm within each word. A schedule paired with its time reverse cancels additive linear drift when matched blocks have equal counts in each mirrored pair and symmetric mean timestamps. Phase-correlated gain changes or pulse distortion can still mimic a tilt. Specify their controls and tolerances before collection. Agreement of observed signs alone cannot establish equal magnitudes or identify a unique cause.

The complex-amplitude calculation and the independent three-dimensional rotation calculation agreed to absolute tolerance 1e-13 on all twelve words at all three settings, including the common-shift null check. Reproduce with signed_intervention.py; signed_intervention.json gives the per-word allocation. No hardware outcomes were obtained. The next empirical requirement is a dataset or acquisition with logged independent drive phases, readout references and interleaved settings.
