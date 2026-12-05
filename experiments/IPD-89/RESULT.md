# IPD-89 — Adjusting R_C alone does not reproduce measured zero-index alternation

All 99 uncoupled integrations (33 resistance levels, 3 initial states) completed. The measured zero-index median peak-height lag correlations were (−.72508, +.33639). The nearest point in the two-coordinate grid occurs at 61.75 kOhm for all three filter conventions.

| Filter | Nearest RC | Lag 1 | Lag 2 | Distance | Core peak (Hz) | RMS |
|---|---:|---:|---:|---:|---:|---:|
| Raw | 61.75 | −.55933 | −.11931 | .48491 | 1120 | 1.89875 |
| Forward | 61.75 | −.53897 | −.13640 | .50810 | 1120 | 1.75637 |
| Zero phase | 61.75 | −.57085 | −.10890 | .47122 | 1120 | 1.62918 |

Even the nearest candidate retains negative lag-2 correlation, whereas the measured median is positive. It is above the approximate nominal series resistance range, so no physical calibration is established. The nominal uncoupled core frequency and voltage scale mismatch also persist. This single-parameter model sensitivity is a negative result. All 99 simulated trajectories, status rows and 297 metric rows retained; no model selected for coupled prediction.
