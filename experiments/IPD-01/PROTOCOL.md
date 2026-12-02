# IPD-01 v0.1 — preregistration draft
## Hypothesis
A model of isolated dynamics can detect a change under physical coupling through held-out prediction errors. This is not a universal interface invariant.

## Dataset and provenance
DOI 10.5281/zenodo.3521009. First network R1 only. Source methods describe 28 measured channels, 30,000 samples per record, 101 strength indices 0–100, and repetitions 1–3. The Fig. 3 caption disagrees on the zero file; reconcile against the archive and source metadata before confirming zero. Preserve original bytes and record hashes. Only voltage v2 is observed; full oscillator state is latent.

## Fixed split
Fit per-node model and scales using zero-coupling repetition 1. Calibrate 95th-percentile window alarm threshold on zero-coupling repetition 2. Evaluate only repetition 3 at all strengths, including zero. Never fit from other nodes or tune on test labels. Distinct repeat recordings avoid overlapping samples across roles. Use lag 8, ridge 0.01, linear and squared lag features, 500-sample disjoint windows; discard incomplete windows. Persistence and mean absolute pairwise Pearson correlation are comparison scores. All scores are oriented upward; a failure of that direction is a valid negative result.

## Primary endpoint
Window-level ROC AUC, false positive fraction on held-out zero, sensitivity by strength; report median score by condition. Positive class is any nonzero nominal coupling. Window AUC is descriptive, not independent-sample inference; windows within a record are dependent. Report each recording separately; only one zero test recording in this split. No significance claim. AUC > 0.5 alone is not adequate evidence. Target for follow-up: AUC >= 0.8, FPR <= 0.1, then replicate with other networks and prespecified strength strata. Do not select thresholds after observing test outcomes.

## Secondary
Spearman association between median residual score and nominal strength, descriptive only. No calibrated estimation yet. Topology detection (C) reserved for a separate experiment using Net_1.dat and held-out comparisons.

## Limits
A residual can reflect drift, noise, partial observability, nonlinear model misspecification, or coupling. Strong synchronization can reduce the diffusive coupling term. A static strength sweep does not establish prospective onset prediction. Causal interpretation is tied to the externally controlled intervention, not residuals alone. No conclusion about universal TMI or metaphysics.

## Reproducibility
Store file hashes, package versions, settings, test split, and Git commit in run metadata. Synthetic unit tests verify code behavior only. Actual archive loading and empirical execution pending.
