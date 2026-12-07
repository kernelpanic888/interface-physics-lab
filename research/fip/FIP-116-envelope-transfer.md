# Archived response does not sharply distinguish the competing pulse-time corrections

Use the six-parameter response with fixed timing corrections from FIP-114–115. For each fit, seven training delays are used and the eighth delay's 100-point Test/Validation scan is predicted.

| Excluded delay (microseconds) | Command .050000 | Gaussian .057590 | Rectangle .063662 |
|---:|---:|---:|---:|
| .05 | 4.62 | 4.59 | 4.61 |
| .15 | 3.59 | 3.71 | 3.93 |
| .25 | 3.40 | 3.29 | 3.41 |
| .35 | 3.13 | 3.04 | 3.04 |
| .45 | 2.93 | 2.75 | 2.67 |
| .55 | 4.10 | 4.16 | 4.20 |
| .65 | 4.41 | 4.50 | 4.61 |
| .75 | 8.17 | 8.48 | 8.82 |
| Equal-delay mean | 4.292 | 4.315 | 4.411 |

Errors are mean absolute differences in percentage points. The fixed command separation has the smallest overall mean, but the Gaussian improves at four of eight delays. The difference between the command and Gaussian overall errors is 0.023 percentage points, and between command and rectangle 0.119 points. No independent repeated acquisitions at different envelope shapes are supplied in this comparison. The folds share training data. The point scores do not establish a statistically resolved physical preference or the realized pulse envelope. Each fit independently estimates nuisance parameters, allowing some compensation of the timing effect.

The earlier zero-offset model has mean error 8.277 points. The three nonzero corrections all improve on it by roughly four points. The empirical evidence supports the relevance of finite timing in this model family; it provides no unique mechanism for the correction.

The independently varied quantity needed is pulse duration or shape at fixed delay with calibration of the actual drive area and detuning, ideally including a phase scan. The ideal model predicts an effective-time ratio (correction divided by programmed duration) of 1, 1.1518 or 1.2732 for the three variants respectively. A direct comparison of detuning phase slopes between two durations removes a common constant timing offset, under otherwise matched conditions.

Reproduce envelope_transfer.py with the same pinned training data and earlier receipts. The FIP-114 default remains 0.05 microseconds. The full predictions and fits are in envelope_transfer.json. [Source data](https://doi.org/10.5281/zenodo.21922738).
