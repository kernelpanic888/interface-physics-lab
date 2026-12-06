# A fixed half turn separates a stable and a changing mean readout

In the Rudinger et al. superconducting-qubit archive, the initial preparation was fixed. Compare two X quarter-turns against no applied gate. Z changes sign for the ideal +Z preparation; the X projection is zero both times. Direct readout measures along Z; a final Y maps the X projection to the Z readout up to sign. This deliberately uses nominal geometry. Four separate circuit ensembles supply the probabilities. The measured changes are operational properties of the preparation-operation-readout chain.

| Readout | Mean signed change, pp | Simultaneous 95% interval, pp | Observed per-setting range, pp |
|---|---:|---:|---:|
| Final Y, XXY minus Y | +0.323 | [−0.725,+1.371] | [−4.79,+7.03] |
| Direct, XX minus empty | −94.198 | [−95.246,−93.151] | [−96.09,−92.77] |

All four words had 1,024 binary shots at each of 39 archive delay labels. Both prespecified thresholds pass for the equal-setting *signed means*. Deleting any one setting gives +0.146 to +0.457 pp for final Y and −94.236 to −94.148 pp for direct. Thirty-eight of 39 individual final-Y point estimates fall inside ±5 pp; all direct estimates fall below −25 pp. Zero individual settings meet both criteria using the simultaneous individual intervals. Opposite signed shifts can cancel in a mean, so this is not a bound on the mean absolute shift, or on every setting. These four circuits omit the mid-circuit measurement; delay labels identify archive strata and are not an intervention under study.

Weighted Hoeffding intervals allow different probabilities per setting and assume independent binary shots conditional on setting and circuit. The archive provides aggregated counts; temporal dependencies cannot be verified from these tallies. The result is retrospective and distinct from the pending four-word FIP-41 test. It demonstrates a readout-specific approximate equality alongside observed change, consistent with known qubit geometry. An independent derivation of the axis or identification of an additive physical charge remains open.

Source: [data](https://doi.org/10.5281/zenodo.5146074), [experimental paper](https://arxiv.org/abs/2103.03008). Both the reduced and full source tables reproduce all 312 count entries for the four words. Run joint_transmon_witness.py with the archive path and then plot_joint_transmon.py.
