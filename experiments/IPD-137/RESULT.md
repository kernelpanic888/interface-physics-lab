# IPD-137 — Nonlinear amplifier rail cap
Frozen protocol 9418cce. 192 trajectories complete, all state files size/hash verified; 18 capped/uncapped free comparisons identical byte-for-byte across seeds and step sizes. Actual ideal g never reaches 7 V even across every RK stage (including transients). Maximum uncoupled g ~6.126 V; raw 64-step median core 1114 Hz, RMS 1.8907, lag1 −.5483, lag2 −.2079; unchanged for 9/8/7 V caps. Real zero-index median peak lags −.725/.336 (IPD-88). Filtered outcomes likewise unchanged.

| Forced anchor | Runs | Maximum g | Fraction of stages exceeding 7,8,9V | Maximum sampled abs states v1/v2/v3 |
|---|---:|---:|---|---|
|5|56|6.0915|0/0/0|2.671/4.277/2.264|
|20|56|5.8534|0/0/0|2.650/4.202/2.128|
|95|56|5.3319|0/0/0|2.616/4.019/1.927|

Hard-capping U3B at 7–9V cannot change the same discrete nominal forced trajectories (no intermediate stage reaches cap). This rejects this particular saturation modification as a sufficient explanation, not unmodeled op-amp behavior in actual hardware. Actual internal voltages were not recorded.

Next: actual diode D1 is identified as 1N4148 in Fig.4. The ideal model assumes fixed .7V turn-on and a discontinuous derivative, whereas a current-dependent diode curve gives a smooth activation. Audit manufacturer diode specifications and derive the series-network current law from Fig.4; calibrate candidate diode model only on uncoupled traces before forcing. No identification of physical cause.
