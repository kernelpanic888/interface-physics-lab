# IPD-146 — History-dependent state at identical effective coupling
Protocol e683dc6; eight 10-second holds finished, 80 finite records plus eight state tables, all 88 hashes verified. The frozen .06 effective coupling and identical circuit parameters are held throughout; only initial-state history differs. R1/R11 are the two retrospectively selected configurations.

|Network|History|Mean signed half margin last 5 s|Repeat 1 / 3|Mean leaf half cosine|Mean paired D|
|---|---|---:|---:|---:|---:|
|R1|Ramp|−.0506|−.0751/−.0262|−.9579|.5091|
|R1|Reset|−.0394|+.0820/−.1607|−.4308|.5269|
|R11|Ramp|−.0608|−.0325/−.0890|−.9784|.5192|
|R11|Reset|+.0905|−.0645/+.2454|−.9776|.5606|

Ramp-history mean margins remain negative in all ten windows for both graphs, not just during the first recorded second. R11 shows opposite mean graph margins despite virtually identical leaf opposition and core order, at the same gain. This supports persistent history-conditioned phase organization in this model, not a uniquely determined physical cause. R1 reset mean is negative too; individual reset repeats disagree in both graphs. No inference of infinite-time stability or exact reproduction of measured D or measured leaf phase.

Source audit: the locally preserved primary article DOI 10.1016/j.dib.2019.105012 describes starting at zero coupling, a 500 ms transient before recording, then stepping potentiometers toward maximum coupling. This supports examining ascending history, rather than assuming every file arose from independent restarts. It does not establish exact dwell times at every subsequent setting, effective calibration, or column-to-node mapping.

Next: independently transfer the frozen .30 effective gain with ascending history to the remaining 18 graphs. Test index5 and index20 without choosing seeds or fitting any new parameter; if middle signature transfers, complete through index95.
