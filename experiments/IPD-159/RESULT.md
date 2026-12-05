# IPD-159 — Coupled parity discriminates near-equivalent zero candidates
All 36 trajectories finished; 72 predeclared anchor voltage records and 36 full 21-row state tables hash/size verified (108 files). All 252 leaf-record extractions nonempty, 810 fits. All 15 lag/ridge settings have negative numerator/H/direct on every fold in all domains.

|Nine layouts|Measured|Typical RC58 rate .9|Typical RC60 rate .9|Low diode RC56 rate1|
|---|---:|---:|---:|---:|
|Mean D5|.79926|.79788|.70426|.73548|
|Mean D20|.47961|.47377|.49756|.48113|
|Mean half margin20|−.16814|−.21537|−.16070|−.22374|
|Mean leaf half cosine20|−.30676|−.41233|−.97530|−.96799|
|Median H|−.14164|−.24094|−.94203|−.93900|
|Median direct gain|−.13483|−.23380|−.94260|−.94050|

Both alternatives reproduce the weak/middle qualitative signature on 9/9. Neither recreates the observed weaker cycle gain; both remain close to the previous overstrong response. These coupled observations discriminate the three frozen near-equivalent zero-only candidates: .9 with RC58 is closer to measured local parity and weak D. In particular, D and graph sign alone do not discriminate the parameter candidates. This does not prove .9 is the physical setting: parameter grid is sparse, hardware component values, effective coupling and mapping still unmeasured, and other model families were not exhausted.

Next: test robustness of the preferred candidate under independent numerical refinement/new initial conditions, and seek primary-source hardware or intervention evidence. A candidate mechanism within a simulator must not be promoted to actual hardware cause without independent evidence.
