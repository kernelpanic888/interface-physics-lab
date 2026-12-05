# IPD-44 — Within-channel residual features

Retrospective control on R11–R20, anchors 5, 20, 95. Retain the IPD-43 raw inputs, target, forward filters, calibration, ridge and scoring. For each of the four supplements and each channel, center both lag blocks by their training means, regress the two supplementary lags on the two raw lags, and whiten the residual covariance within the channel. Apply the training transform to repeat 3. Check training orthogonality and unit covariance to absolute tolerance 1e-8. Preserve source grouping in the deletion score.

Replay the 30 baselines, report paired changes in D per anchor for all four supplements, and compare the middle contrast-minus-low gap to IPD-43. Cross-channel covariance and changes to the ridge parameterization remain possible explanations. This control does not identify a physical cause.
