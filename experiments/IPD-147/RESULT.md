# IPD-147 — Ascending history restores the middle signed margin
Frozen protocol 22e920c, implementation e82b22a, audit 3e981bf. All 36 trajectories completed 21 settings; 756 raw voltage records and 36 state tables verified by SHA-256; all paired D and phase rows retained.

|18 held-out configurations|Measured|Independent start .30 (IPD-145)|Ascending .30|
|---|---:|---:|---:|
|Mean D5|.7817|.7217|.7214|
|Mean D20|.4870|.5562|.5089|
|Mean signed half graph margin5|−.0360|−.1501|−.1670|
|Mean signed half graph margin20|−.1536|+.1034|−.1548|
|Negative middle margin|18/18|1/18|17/18|
|D20 < D5|18/18|17/18|18/18|
|Both|18/18|1/18|17/18|
|Mean leaf half cosine20|−.3229|−.7882|−.9531|
|Mean core order20|.8328|.7835|.7831|

The frozen transfer gate passes. At effective coupling .06, the ascending history restores the measured *mean* negative graph margin and low D on most held-out configurations without fitting by either outcome. Independent starts differ in seed scheme as well as history; IPD-146 supplied a controlled same-seed history comparison only for R1/R11. The simulated leaf opposition is far too strong, weak half margin is more negative than measured, and no strong anchor has been simulated yet in this ascending trajectory. The gain itself has not been calibrated on hardware; provisional channel ordering remains unverified. This is evidence of a possible history-sensitive mechanism in a model, not proof of physical cause.

As required by frozen gate, continue exact saved states from index20 through 95 without reinitializing, using the identical numerical equations, intervals, clocks and smooth gain. Evaluate the full joint three-anchor signature without further parameter fitting.
