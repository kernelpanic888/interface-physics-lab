# A shared response law predicts an omitted delay

Fit the frozen seven-parameter response model on seven training scans and predict all 100 test measurements at the eighth delay, repeating for each delay. No outcomes from the omitted delay enter its fit. Compare two models differing in whether the coefficient of bias can have a nonzero intercept at zero delay. The analysis is retrospective because previous test outcomes informed the choice of model.

| Omitted delay (microseconds) | FIP-111 frozen error | Zero intercept | Free intercept |
|---:|---:|---:|---:|
| .05 | 27.26 | 11.42 | 4.65 |
| .15 | 9.50 | 11.63 | 3.60 |
| .25 | 5.79 | 9.86 | 3.47 |
| .35 | 14.00 | 6.59 | 3.20 |
| .45 | 24.61 | 5.26 | 2.98 |
| .55 | 34.03 | 3.83 | 4.09 |
| .65 | 41.81 | 5.52 | 4.39 |
| .75 | 46.25 | 12.11 | 8.17 |

Errors are mean absolute differences in percentage points. Equal-delay means are 25.41, 8.28 and 4.32 respectively. Free intercept improves on zero intercept at seven of eight delays. In the free model, the effective phase is (k t+k0)x+omega t+phi; k0/k has units of time. Across the eight correlated fits it ranges approximately from 0.047 to 0.053 microseconds. The archive's gate_time label is 0.05 microseconds for the transfer scans. This numerical proximity suggests a timing hypothesis. It is not independent evidence that gate_time is precisely the missing phase accumulation time; there are multiple pulse durations and readout effects, and the ratio was fitted from the response. The folds are not independent determinations of a universal time increment.

The next control is to fix k0=k*0.05 using the recorded gate-time label before fitting, then compare omitted-delay scores with a free intercept and zero intercept, while examining whether the actual pulse schedule justifies that time contribution. A causal timing claim needs separate interventions on gate duration with readout and detuning calibrated.

Reproduce with shared_delay.py; reads the eight pinned Train payloads from outputs/fip108 and the earlier test receipt. All fits, successful start counts and predictions in shared_delay.json. Data source [Zenodo 21922738](https://doi.org/10.5281/zenodo.21922738).
