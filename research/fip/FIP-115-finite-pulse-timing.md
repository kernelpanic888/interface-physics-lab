# Command separation and effective detuning sensitivity can differ

Model a resonant two-level system prepared along +Z. Apply a finite nominal pi/2 X pulse, free evolution for T, then a second identical pi/2 pulse with scanned phase phi. A constant small detuning delta acts throughout. Let theta(s) be the integrated resonant drive from the start of a pulse to time s, with theta(tau)=pi/2. To first order in detuning, the first pulse generates an X component delta times the integral of sin(theta(s)) ds. Free Z evolution contributes delta T. For the second pulse the readout sensitivity contributes the integral of cos(theta(s)) ds; symmetry of the envelope makes it equal to the first integral. The resulting fringe phase slope at zero detuning, in the convention of finite_pulse_timing.py, is

    T_eff = T + 2 integral_0^tau sin(theta(s)) ds.

This formula depends on the specified preparation, pulse areas, symmetric envelope, and constant detuning. For a rectangular pulse it reduces to T+4 tau/pi. For a Gaussian truncated symmetrically at +/-3 sigma and normalized to pi/2 area, the numerical multiplier is 1.15180767.

| Pulse duration (microseconds) | Start separation correction | Rectangular correction | Gaussian correction |
|---:|---:|---:|---:|
| .025 | .025 | .031831 | .028795 |
| .05 | .05 | .063662 | .057590 |
| .10 | .10 | .127324 | .115181 |

Independent Bloch rotation simulation at two time resolutions and central-difference step sizes agreed with the integral within 1e-6 microseconds in all six cases. T=.35 microseconds. At the archive's nominal duration .05, both ideal dynamical models predict corrections larger than the fixed .05 of FIP-114. The simulations are synthetic; they do not determine the actual phase accumulation of the superconducting device, which uses bias modulation, finite drive and a particular pulse schedule. The simple command separation is therefore not compelled by general two-level dynamics.

Next, compare the two envelope-constrained corrections with .05 and the free offset on the same leave-delay-out scans, before concluding whether the archive discriminates among timing models. A prospective discrimination requires independent changes of duration or shape and calibration of actual drive area and detuning. Reproduce with finite_pulse_timing.py; receipt finite_pulse_timing.json.
