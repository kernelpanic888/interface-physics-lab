# IPD-79 — The nominal branch threshold is incompatible with raw measured voltage scale

Median channel statistics over ten configurations and two repeats. Derivative RMS is divided by the channel RMS and expressed per sample.

| Data | Anchor | Raw RMS | Raw proxy q99 | Raw inactive fraction | RMS-matched inactive fraction |
|---|---:|---:|---:|---:|---:|
| Measured | 0 | 1.41142 | 1.75674 | 1.00000 | .78350 |
| Measured | 5 | 1.43221 | 1.76126 | 1.00000 | .78440 |
| Measured | 20 | 1.45958 | 1.78799 | 1.00000 | .79880 |
| Measured | 95 | 1.47125 | 1.79636 | 1.00000 | .79980 |
| Simulated | 0 | 1.88986 | 2.37176 | .79100 | .80620 |
| Simulated | .05 | 1.93207 | 2.35705 | .75850 | .80820 |
| Simulated | .10 | 1.95030 | 2.36772 | .75660 | .81210 |
| Simulated | 1 | 1.90665 | 2.37205 | .78460 | .81220 |

The measured proxy q99 is below the nominal threshold ~2.1265 V. Centering and matching the RMS to the simulated zero-coupling median 1.88986 makes the median gate coverage comparable to simulation. Measured skewness is much closer to zero and normalized derivative RMS is larger. Thus amplitude adjustment can recover a nontrivial gate but does not validate the physical model, polarity, or acquisition transfer. All 13,440 channel-transform rows and 160 input hashes retained.

Next calibrate an affine measurement transform using only index-zero training recordings and nominal uncoupled simulated summaries, then keep it fixed across all measured coupling anchors. Test positive and negative polarity, and a time-scale correction derived from the zero-index core peak, with no graph-based calibration.
