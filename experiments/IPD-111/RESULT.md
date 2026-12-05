# IPD-111 — Nominal forced leaves fail to reproduce systematic experimental opposition

Means across 280 measured leaf/parent records per anchor (20 graphs × 7 leaves × 2 repeats), two simulated initial states per record.

| Anchor | Signal | Half phase cosine | Fraction negative | Core phase cosine | Peak-height lag-2 |
|---|---|---:|---:|---:|---:|
| Weak | Measured | −.0557 | .6464 | .3364 | .4044 |
| Weak | Simulated raw | +.0315 | .4161 | .6576 | −.2038 |
| Middle | Measured | −.3282 | .8714 | .9007 | .5208 |
| Middle | Simulated raw | +.0012 | .4964 | .9324 | .5061 |
| Strong | Measured | +.1048 | .4286 | .9806 | .8141 |
| Strong | Simulated raw | +.9224 | .0036 | .9985 | .9313 |

At middle the nominal leaf response reproduces a strong core alignment and similar lag-2 amplitude correlation but does not prefer the opposite half phase. Even when directly driven by the recorded parent waveform, the average result has nearly zero half-phase cosine. The candidate forward output filter shifts phase considerably relative to the already filtered input; zero-phase filtering preserves the qualitative result. Neither implementation recreates the measured opposition. This is a proxy drive, using recorded filtered parent, assumed mapping, nominal K and scale corrections, and ignores feedback on the parent.

All 5,880 metric rows, calibration and hashes retained. Next test whether the two initial states support different phase branches and whether fitting the initial leaf state only on a short prefix of the measured trajectory predicts the phase branch on a disjoint held-out suffix. This examines initial-state dependence without fitting the suffix or graph parameters.
