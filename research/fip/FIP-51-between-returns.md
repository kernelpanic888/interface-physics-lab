# Does an unchanged readout distinguish conservation from a cyclic return?

Four ideal quarter-turns about X return every Bloch vector to its initial value. FIP-50 sampled only multiples of four; its resolved cells used YYY preparation, which moreover lies on the nominal X axis and therefore remains fixed between full turns too. Its equivalence intervals still describe the measured probabilities, but those four cells cannot by themselves isolate a property specific to the chosen readout.

All three readouts were available for 210 of 945 planned date/preparation/repetition cells. The diagnostic subset contained 115 of 395 possible cells where nominal direct readout would change by at least 0.25 off a full return. All 115 had matching before/after shot totals across readouts. Missing circuits are explicitly recorded. The selected Y and runner-up YYY nominally measure opposite signs of the same X projection. Their similar absolute responses are consistent with that geometry.

| Subset | Matched cells | Median absolute change Y | YYY | Direct readout |
|---|---:|---:|---:|---:|
| Original 16,32,64 repetitions | 45 | 3.00 pp | 3.57 pp | 3.00 pp |
| Diagnostic off-return cells | 115 | 4.00 pp | 4.00 pp | 50.67 pp |

In 73/115 cells Y changed by at most 5 pp while the direct readout changed by at least 25 pp. For YYY this count was 74/115. In contrast, the original cells had zero such joint successes for either suffix. The diagnostic subset was chosen for a large *nominal* direct contrast; the measured 50.67 pp describes that subset only. The comparison groups also differ in preparation composition and sampled lengths, so their difference is not a causal estimate.

With familywise 95% difference intervals over 315 distinct primary circuit probabilities, neither suffix produced a single joint certificate. Median interval widths for Y, YYY and direct readout were respectively 63.25, 63.43 and 39.83 pp. Equal shot totals do not guarantee equally narrow intervals; sampling precision depends on the underlying probability. The observed patterns separate blind and sensitive readouts descriptively and provide no demonstrated advantage of Y over YYY. The individual FIP-50 certificates and a joint witness of motion test different propositions.

Reproduce with ion_between_returns.py DATA_DIRECTORY and plot_between_returns.py. Source paths and verified digests are retained in FIP-37. A targeted acquisition at an off-return setting with a non-axis preparation and adequate precision could test joint preservation and motion directly, with multiplicity fixed in advance.
