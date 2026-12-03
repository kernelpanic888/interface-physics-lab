# IPD-19 — Low-frequency addition explains most of the middle loss in this test

| Input at middle anchor | Mean D (four networks) |
|---|---:|
| Core 1150–1180 Hz | .732 |
| Core + 0–999 Hz | .479 |
| Core + 1000–1149 Hz | .730 |
| Core + 1181–1300 Hz | .744 |
| Core + 1301 Hz and above | .548 |
| Full | .467 |
| Full without 0–999 Hz | .551 |
| Full without 1000–1149 Hz | .468 |
| Full without 1181–1300 Hz | .463 |
| Full without 1301 Hz and above | .475 |

Adding 0–999 Hz brings middle D close to full in aggregate and lowers it in each network. Removing it from full improves each network. Adding 1301 Hz and above also lowers D in all four but removing it from full improves three and worsens R14, so its contribution depends on the background. Adjacent zones do not reproduce the loss alone. Widths and energy differ: the low zone contains 6.55% of centered test variance on average, the high zone 0.72%. The low bin includes DC, which is removed by training normalization; these boundaries do not identify narrower frequency causes.

Score decomposition explains the change within the estimator. In the core-only run, the average direct-minus-alternative margin is +.05268 from log reduced-model errors and +.01511 from the negative log full-model-error term. With the low zone added, the terms are +.03828 and −.04214. The largest change in signed mean margin comes from the full-model baseline, which is target-dependent. The reduced-model term also drops. Margins are edge-weighted and the terms do not partition rank wins linearly. This identifies how the ranking changes within this scoring formula. It does not identify a physical cause, nor separate power from the specific spectral/temporal structure of the broad zone. The analysis uses existing recordings at index 20; channel mapping remains assumed.

Recomputed all 40 D aggregates and margin components from retained comparisons. Both baselines matched IPD-17. All scores, errors and inputs are retained.
