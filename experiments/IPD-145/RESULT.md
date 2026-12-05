# IPD-145 — Frozen shifted-gain transfer fails the joint criterion
Protocol b445297. All 132 independent-start simulations finished successfully; every raw trajectory contains 30,000×28 finite float64 samples and all SHA-256 hashes and sizes were verified. All 60 measured paired D and 120 measured phase rows exactly match IPD-142.

Core-only ramp index selection (IPD-144) yields D for R1 nominal/fixed/smooth .7272/.8265/.5327 (measured index20 .4809), R11 .7082/.6843/.5360 (measured .4185). Smooth is closer for these two retrospective networks, but not an exact D match.

Frozen .30 smooth effective gain, independent starts, held-out 18 configurations (excluding R1/R11):

|Quantity|Measured 5/20/95|Simulation 5/20/95|
|---|---|---|
|Mean D|.7817/.4870/.6914|.7217/.5562/.8018|
|Mean signed half graph margin|−.0360/−.1536/+.3318|−.1501/+.1034/+.1634|
|Mean leaf half cosine|−.0599/−.3229/+.0943|−.1080/−.7882/+.7652|
|D dip|18/18|17/18|
|Negative middle and positive strong margin|18/18|1/18|
|Both|18/18|1/18|

R1/R11 middle margins remain positive at both 32 and 64 substeps (+.1937/+.2039 and +.1442/+.1441). Thus a core-only inferred coupling shift alone does not generalize the observed signed graph phase signature. It retains a D dip and overstates leaf opposition. Neither arbitrary gain correction nor D dip alone identifies the physical cause.

Next: separate history from coupling by comparing identical effective coupling .06 (smooth .50 index12 vs .30 index20) reached by different paths, using common initial states and frozen two-network calibration. Evaluate whether the negative graph margin is transient or persistent under a long constant-gain hold. No claim of actual gain calibration or channel mapping.
