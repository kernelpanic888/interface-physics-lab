# FIP-36 · Selecting a readout without ideal pulse axes

At archive delay 500, 50 distinct calibration words supplied empirical preparation, readout and gate-insertion tables. Gram condition number 6.84. Each candidate pair was excluded in full from calibration. The fitted maps use a four-dimensional linear state and context-independent composition. All other 38 settings were scored without refitting. Data: Zenodo 5146074, no_Iz member; the JSON includes its digest and all contrasts.

| Final sequence | Frozen forecast P0(XY+s) minus P0(YX+s) | Mean measured |
|---|---:|---:|
| bare | +.0264 | +.0340 |
| XXX (selected) | +.4134 | +.4601 |
| Y | +.3299 | +.4787 |
| YYY | −.4112 | −.4673 |

XXX improved the absolute contrast over bare in 38/38 settings. Its predicted margin over YYY in absolute contrast was only .0022. It achieved the largest measured absolute contrast in 8/38 settings (ties included), within .05 of best in 34/38. Mean regret relative to the per-setting best was .0251. Compared with the expected contrast under uniform choice among the three nonempty suffixes, the selected suffix scored .0086 lower. The calibration distinguished the nearly blind context and predicted contrast signs, but offered no measured selection advantage over that simple rule on this menu. Frequency comparisons share sequences and apparatus. All candidates had been studied retrospectively; only the fit uses disjoint words. Each of the 152 test contrasts agreed with the separately extracted FIP-35 receipt.

Reproduce with select_readout.py /path/to/2103.03008.zip then plot_readout_choice.py. To distinguish predictive ranking from detection of the bare control, a new menu needs both sensitive and insensitive nonempty readouts on an independent series.
