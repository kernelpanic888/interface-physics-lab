# IPD-132 — Lag order and regularization sensitivity
Frozen protocol ad2d7de. 3,600 unique fits and transfer identities verified. Middle, 40 network-repeat folds per configuration:

- Measured: all 15 order/alpha configurations yield N<0, H<0, direct gain<0, stable recurrence in **40/40** folds each. Median H ranges −.1328 to −.1556. Median heldout MSE gain over leaf-only ranges .11–1.11%.
- Nominal: N and H negative in 8–14/40; direct negative in 11/40; all stable. Median H positive .0169–.0354. Heldout gains 0–.24%.

Thus the observational alternating gain sign contrast is robust to this model-order and ridge grid, and independent direct parity gain. Neither this nor the weak one-step predictive benefit proves causal input-output direction. All weak/strong negative cases retained. A physical model must reproduce both the real alternating sign and magnitude/occupancy under independently justified circuit parameters, not merely fit regression or match one anchor.

Next: audit existing forced circuit simulator and physical parameter sensitivity to determine whether a documented adjustment can reproduce the measured sign without fitting to the held-out middle condition.
