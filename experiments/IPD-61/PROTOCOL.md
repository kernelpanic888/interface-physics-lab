# IPD-61 — Flip residual polarity at fixed per-channel spectra

Reuse the IPD-60 aligned mixtures. Flip the residual on 14 of 28 channels using four seeded balanced masks shared across repeats, networks and anchors. Include a global sign inversion, which preserves cross-channel covariance inside the residual. Keep the core unchanged. Verify per-channel spectral power, covariance eigenvalues and aligned reference ranks. Report paired D changes for each mask and anchor. The sign edits change phase and alignment of recorded voltages and are offline controls.
