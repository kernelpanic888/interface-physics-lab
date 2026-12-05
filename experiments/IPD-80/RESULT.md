# IPD-80 — Zero-index calibration recovers some ranking, leaving large model error

Mean D for positive and negative polarity, both derivative stencils, with time correction off/on.

| Window | Polarity | Time corrected | Weak | Middle | Strong |
|---:|---:|---|---:|---:|---:|
| 9 | − | no | .44038 | .38065 | .48800 |
| 9 | − | yes | .45108 | .38410 | .48321 |
| 9 | + | no | .71956 | .56823 | .53494 |
| 9 | + | yes | .67748 | .56563 | .55279 |
| 13 | − | no | .45522 | .37447 | .47829 |
| 13 | − | yes | .46213 | .37600 | .47967 |
| 13 | + | no | .73166 | .57311 | .54894 |
| 13 | + | yes | .69421 | .54821 | .55432 |

Positive polarity produces more informative rankings at all anchors; measured gate coverage is no longer 100%. The positive nine-sample time-adjusted equation has held-out relative errors 1.137, .889 and 1.957 across anchors. These remain large despite some ranking improvement. The time correction and polarity alternatives were reported without selecting a winning model. As in IPD-78 ranks are from training coefficient estimates, while prediction errors are held out. The calibration is a candidate transform, not measured hardware gain or time scaling.

Retained all 240 coefficients and 480 evaluation rows, including per-channel scale, offset and time-ratio provenance. Next test whether the nominal uncoupled homogeneous differential equation actually describes the measured inactive waveform. Learn its three linear differential coefficients at index zero without graph input and evaluate on other zero-index repeats; measure conditioning and compare against the nominal model before deploying any estimated coefficients.
