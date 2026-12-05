# IPD-173 — History-dependent pair assignment persists, not just average cut
220 record matrices (36 model baseline, 144 hold checkpoints, 40 original measured middle), 144 hold-vs-baseline comparisons; invalid gate/variance cases explicitly retained. 

|Hold checkpoint|History|Valid pairs|Mean own-baseline correlation|Mean opposite-history baseline correlation|Own larger|
|---|---|---:|---:|---:|---:|
|1st second|Ascending|15/18|.815|.058|15/15|
|1st|Constant|14/18|.867|.064|14/14|
|10th|Ascending|15/18|.742|.054|15/15|
|10th|Constant|14/18|.761|.107|14/14|
|20th|Ascending|15/18|.699|.051|15/15|
|20th|Constant|15/18|.718|.075|15/15|
|30th|Ascending|15/18|.686|.054|15/15|
|30th|Constant|15/18|.671|.105|14/15|

Inversion-invariant pair matrices retain substantial association with their own initial state after 30 s, rather than just the same average graph cut. Within adjacent gated sample times, mean Hamming fraction .00134 (ascending), .00149 (constant), .00249 (measured); fraction of any changes .0372/.0412/.0679. Independent measured repeats have mean pair-matrix correlation .1379, but these are independent sweeps, not same-path continuous observations. Model grouping persists more than one record interval; no proof of infinite-time attractor separation or real-hardware path dependence. Together IPD149/157/172/173 establish a controlled finite-time history effect in the specified model; they do not identify actual physical component values.

Next: finish smooth-law periodic orbit and exchange branch checks, then use real-hardware discriminator IPD170 rather than claim parameter causation from scalar recordings.
