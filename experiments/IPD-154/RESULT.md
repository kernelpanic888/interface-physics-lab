# IPD-154 — Full signature retained after zero-only heterogeneous calibration
Protocol 7711f46b; all 20 exact-state continuations completed 75 settings. 1,500 voltage records and 20 state tables size/hash verified, with IPD-153 first 21 settings retained. Nine matched layouts R12–R20:

|Mean / count|Measured|Prior smooth ascending|Zero-calibrated ascending|
|---|---:|---:|---:|
|D5 / D20 / D95|.7993/.4796/.6745|.7265/.5128/.7340|.7775/.5187/.7737|
|Signed half margin5/20/95|−.0378/−.1681/+.3588|−.1562/−.1810/+.1909|−.0646/−.2092/+.1926|
|Leaf half cosine5/20/95|−.0328/−.3068/+.0310|−.1419/−.9747/+.4982|−.0279/−.5993/+.0098|
|D dip|9/9|9/9|9/9|
|Phase reversal|9/9|8/9|9/9|
|Both|9/9|8/9|9/9|

R11 additional model D=.7499/.6216/.7789, signed margins −.1070/−.1416/+.1108, joint criterion passes. The common nine calibrated model matches the qualitative joint signature in every graph and reduces weak and strong leaf-cosine errors substantially. The strong D remains too high, strong signed margin too low, middle leaf opposition still excessive and formal parity gain still about threefold too large (IPD-153). This is improved explanatory sufficiency in the simulator, not proof of unique hardware mechanism or actual parameters. Source channel-node mapping remains unverified.

Next: IPD-155 frozen same-seed assignment controls, testing homogeneous shift vs dispersion and node-specific calibration. Distinguish which change generates the weakened cycle response while retaining graph-level signature.
