# IPD-28 — Internal gain selection improves the middle but fails the endpoint criterion in two networks

| Excluded network | Selected gain | Weak delta D | Middle delta D | Strong delta D | Pass |
|---|---:|---:|---:|---:|---|
| R11 | .375 | −.007 | +.023 | −.006 | Yes |
| R12 | .375 | −.028 | +.006 | +.001 | No |
| R13 | .250 | +.029 | +.008 | −.004 | Yes |
| R14 | .500 | −.074 | +.051 | +.048 | No |

The mean deltas are −.01986, +.02173 and +.00987. Every network improved in the middle, but the weak endpoint loss exceeded the fixed .02 tolerance on R12 and R14. The average weak loss would hide these failures. This is an internal test of the selection rule in four previously inspected networks from one apparatus. Per-condition regressions still use repeat 1 of the evaluated network. Only contrast-gain selection excludes its outcomes. The result does not justify a general replacement for the baseline.

Verified all 96 grid means (60 new, 36 imported) against 42 edge ranks each and checked the complete grid. Outputs retain source hashes, predictions' error arrays and ranks. No new networks examined.
