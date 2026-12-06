# The nominal geometry already predicts a hidden and a visible contrast
For +Z preparation the two FIP-41 sequences YXYY and YYXY end at −X and +Y under nominal quarter-turns. They have identical Z projection. Appending X leaves −X fixed and takes +Y to +Z. Outcome-zero probabilities are therefore (0.5, 0.5) before the final X and (0.5, 1) afterwards. The absolute contrasts 0 and 0.5 require no device data once the gate geometry and preparation/readout are assumed. The initial word selection used empirical data; this algebraic explanation was checked afterwards.

| Model in fitting order | Pooled held-out RMSE, pp | Delays better than previous model | FIP-41 low/high at delay 500, pp |
|---|---:|---:|---:|
| Nominal, zero fitted parameters | 2.513 | — | 0 / 50 |
| Calibrate two readout endpoints | 1.748 | 39/39 | 0 / 47.03 |
| Also calibrate isotropic contractions | 1.758 | 6/39 | 0 / 47.25 |
| Also calibrate rotation vectors | 1.634 | 29/39 | 2.05 / 48.60 |

All models used the same 42 held-out words; calibrated models used the same 50 training words per delay. The data are the verified Zenodo 5146074 no_Iz measurements used in FIP-43. Opposite readout attenuations cannot separate two equal Z projections. Isotropic contractions likewise keep a zero projection zero. The first three models thus enforce a zero low contrast. Free rotations relax it; their low/high forecasts satisfy both thresholds in 34/38 other calibrations versus 38/38 for the other three. This is a distinction between an assumption and an independently supported prediction. The best pooled forecast was from the full model, with the largest sequential reduction in error occurring at the readout step. This model-order comparison does not localize a physical error source. A first-principles derivation would need to infer the relevant structure without supplying the ideal geometry. A test distinguishing the candidate geometries should target the small calibrated departures on genuinely unmeasured circuits and account for calibration uncertainty.

Reproduce with geometry_ablation.py then plot_geometry_ablation.py. Receipt stores predictions for all four models and all 39 delays with the words in evaluation order.
