# IPD-141 — Transfer of frozen coupling calibration
Protocol 04b8514. 3,024 complete new trajectories across remaining 18 networks; all SHA-256 and sizes verified, no omitted cases. IPD-140 selection hash unchanged. Mean of network means:

| Model | Index | Half cosine | Peak parity occupancy | Core cosine | Core gain |
|---|---:|---:|---:|---:|---:|
|Measured|5|−.0531|.0170|.3248|.5943|
|Measured|20|−.3193|.1347|.9002|.9464|
|Measured|95|+.0996|−.0868|.9810|.9413|
|Original nominal|5|+.0307|−.0007|.6638|—|
|Original nominal|20|+.0020|−.0714|.9324|—|
|Original nominal|95|+.9215|−.9621|.9984|—|
|Fixed .75|5|+.0314|−.0013|.5320|.6008|
|Fixed .75|20|−.1160|+.0085|.8043|.9557|
|Fixed .75|95|+.8689|−.9153|.9961|.9551|
|Smooth .50|5|−.1110|+.0590|.3728|.4865|
|Smooth .50|20|−.1061|+.0989|.9830|.7964|
|Smooth .50|95|+.8990|−.9261|.9935|.7831|

Fixed .75 yields negative middle half cosine in 18/18, below both weak and strong in 18/18, better middle half magnitude than archived nominal in 17/18. Peak parity positive 13/18, closer to measured in 18/18 but magnitude much too small. Smooth .50 gives negative middle half cosine and positive parity in 14/18, parity closer in 15/18, but half middle contrast only 11/18 because weak is also negative. Strong fails severely for both. Existing nominal reference used eight substeps, as specified.

Thus a frozen effective-gain shift recovers part of the experimental phenotype at unseen-by-calibration networks, but neither candidate matches all anchors, and actual coupling calibration is not established. No unique physical cause. Next: transfer these exact frozen parameters to the full feedback network simulator (not just recorded parent forcing), evaluate actual ranking dip and signed half-frequency graph margin with unchanged topology and predictor. Include original nominal control and measured comparison; do not recalibrate.
