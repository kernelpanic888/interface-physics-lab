# IPD-140 — Effective gain calibration away from middle
Frozen protocol 8cc377d. 952 complete trajectories, all hashes verified. Selection frozen before validation (SHA256 ff6ebd13d53eac20edf391d025f185a58498afbbb9cac87cc7c540edf2fcabb4), 392 calibration rows R1 repeat1 only at 5/95, no half-phase objective. Fixed model selected factor .75 (objective .01439 versus .02767 at 1); typical smooth .50 (.04016 versus .06855 at 1).

Middle validation:

| Network | Model | Scale | Half cosine | Half occupancy | Peak parity | Core cosine | Core gain |
|---|---|---:|---:|---:|---:|---:|---:|
|R1|Measured|—|−.4053|.4000|.2221|.8887|.9446|
|R1|Fixed|.75|−.1043|.2000|.0009|.7983|.9479|
|R1|Smooth|.50|−.1261|.1128|.1237|.9802|.7899|
|R11|Measured|—|−.3215|.3163|.1812|.9212|.9558|
|R11|Fixed|.75|−.1511|.2219|.0080|.8268|.9665|
|R11|Smooth|.50|−.1617|.1500|.1487|.9847|.8042|

Both frozen factors improve middle direction relative to scale1; smooth .5 reproduces positive peak parity occupancy on both networks, unlike nominal. Magnitudes remain too small, core gain and cosine mismatch, and strong smooth remains uniformly aligned when measured is not. Weak smooth also generates negative half cosine and positive peak parity, so the middle-specific shape is not established. Effective gain factors are much larger shifts than hypothetical divider loading in IPD-136, not actual measured circuit calibration. This is a partial candidate effect; not physical cause proof.

Next: use exactly frozen .75 fixed and .50 smooth scales on R2–R10/R12–R20 at all anchors/repeats, compare against observed and original nominal (already archived), no further fitting. Assess middle sign, magnitude and weak/middle contrast across networks; preserve strong failures. 
