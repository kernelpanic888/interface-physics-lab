# IPD-29 — Forecast-error selection improves middle ranks with one strong-regime failure

Gain selection used only a separate block of repetition 1 and no graph labels. Repetition 3 scores were read only after the selection table was written.

| Network | Weak delta D | Middle delta D | Strong delta D | Criterion |
|---|---:|---:|---:|---|
| R11 | 0 | +.085 | −.082 | Fail |
| R12 | 0 | +.039 | +.010 | Pass |
| R13 | 0 | +.059 | +.007 | Pass |
| R14 | 0 | +.051 | 0 | Pass |

The rule chose gain zero at all weak anchors. It improved all four middle scores by a mean .059, while the strong mean fell by .016. R11 strong exceeded the .02 loss tolerance. Lower forecast error does not guarantee better edge ranking. Whole-record offline preprocessing shares information across time blocks within repeat 1. This is diagnostic use of previously examined recordings, with assumed mapping and no prospective validation. All 12 choices independently verified against the 96 recorded validation errors.
