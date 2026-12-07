# The archived pulse duration replaces a fitted timing correction

Use the shared effective response from FIP-113 with k0 fixed to 0.05 k. In each fold seven Train delays determine the six remaining parameters. All outcomes at the omitted delay are excluded from fitting; the paired Test/Validation acquisition at that delay supplies 100 score points.

| Delay (microseconds) | Fixed 0.05 | Zero | Free |
|---:|---:|---:|---:|
| .05 | 4.62 | 11.42 | 4.65 |
| .15 | 3.59 | 11.63 | 3.60 |
| .25 | 3.40 | 9.86 | 3.47 |
| .35 | 3.13 | 6.59 | 3.20 |
| .45 | 2.93 | 5.26 | 2.98 |
| .55 | 4.10 | 3.83 | 4.09 |
| .65 | 4.41 | 5.52 | 4.39 |
| .75 | 8.17 | 12.11 | 8.17 |

Mean absolute errors in percentage points: fixed 4.292, zero 8.277, free 4.320. The fixed model reduces mean error by about 48% relative to zero with the same number of fitted parameters. The small difference from the free fit is descriptive, not a claim of superiority.

The source code experiment/code/qick_programs.py, class RamseyProgram_V2, schedules identical nominal pi/2 pulses at t=0 and t=q_delay+q_pulse_len. The first pulse has a Gaussian envelope; its programmed length is q_ramp_len. Static pickle inspection confirms both q_pulse_len and q_ramp_len are 0.05 in calibration.pkl, Train_0.35.pkl and Test_0.35.pkl. The gate_time metadata differs (0.4 in calibration, 0.05 in later records) despite these identical pulse configuration fields. Therefore the gate_time label alone does not demonstrate that the physical pulse duration changed between these scans. The scheduling evidence supports using 0.05 as a commanded start-to-start timing correction; the effective dynamical phase accumulated during finite pulses need not equal free evolution over their full duration. Actual hardware pulse timings and calibrated phase accumulation remain unmeasured here.

The observed improvement is retrospective, and the fixed value was motivated by FIP-113's fitted offset and source metadata. A discriminating physical test is to vary the programmed pulse duration independently at fixed sensing delay and check the coefficient of bias, with separately calibrated drive gain and readout. If the effective timing correction really tracks pulse start separation, the fitted bias phase slope should change linearly with duration. Other finite-pulse dynamics can violate that simplified prediction.

Reproduce fixed_gate_delay.py using the archived Train records. shared_delay.py's original zero-offset and free-offset defaults remain unchanged. The full numerical receipt is fixed_gate_delay.json. [Source data and code](https://doi.org/10.5281/zenodo.21922738).
