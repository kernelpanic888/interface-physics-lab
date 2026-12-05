# IPD-136 — Coupler component audit
Frozen protocol 6f6e83c. 3,360 node rows, 5,040 edge rows, 606 divider values; threshold consistency verified. Manufacturer datasheet retrieved and hashed; provenance README, PDF retained locally. The article (DOI 10.1016/j.dib.2019.105012) names X9C103, states 101 index settings, and shows ±9V op-amp rails but no potentiometer wiring in the detailed circuit figures. The part has 100 positions and 99 resistor increments; exact correspondence to all 101 files is not established.

Hypothetical loaded divider on a 500kΩ virtual-ground input yields gain ranges .05044–.05046, .20120–.20148, .95851–.95892 at 5/20/95. The maximum absolute difference from assumed index/100 over the grid is .00992; tolerance and wiper resistance do not imply a large gain change in this particular topology. No claim that this is the implemented wiring.

|Index|All-node sum fraction >5V before attenuation|>9V before|>5V after assumed gain|Leaf difference max|
|---|---:|---:|---:|---:|
|5|.215814|.052450|0|5.459 V|
|20|.019750|.000523|0|3.143 V|
|95|.000342|.000001|.000299|2.054 V|

Pre-attenuation ideal hub sums frequently exceed proposed rail levels at weak coupling, substantially less at middle; provisional leaf differences never exceed 5 V at middle. Actual internal nodes, unsampled peaks, true mapping and placement of divider remain unknown, so this is not observed saturation or proof against it. The documented ±9V rails also constrain internal nonlinear amplifier U3B in Fig.4: ideal piecewise source in the simulator has no upper cap. This is a new physically motivated test, not claimed cause.

Next: quantify nominal hidden amplifier drive beyond rails and test hard saturation of the nonlinear amplifier at the documented rail (with lower limits only as sensitivity); calibrate on uncoupled independent waveform statistics before coupled replay. Explicitly retain failure if rail-limited nominal model does not match uncoupled data.
