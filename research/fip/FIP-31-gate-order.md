# FIP-31 — Forecasts for exchanging a local operation and CNOT

A T gate on the controlling qubit acts diagonally in the control basis and commutes with ideal CNOT. A square root of X on the target commutes with each conditional target action (I or X). Exchanging these placements gives two order-sensitive controls. The script checks the four exact ideal channel predictions, including the irrelevance of a global phase.

For a common preparation map S and measurement map M, the no-operation table is B0=MS and single-operation tables are Bk=M Gk S. When B0 is invertible, the forecast for local first is B_C B0^-1 B_L. Subtract the CNOT-first table in the opposite order. The middle calibration factors cancel under the assumption of common maps. This construction is invariant to consistent invertible reparameterization of the latent state. The RMS uses the actual measured output/preparation grid; arbitrary changes in reported measurement units could change the RMS. Combining single-operation records additionally assumes stationary, context-independent composition. The source does not contain target AB and BA sequence measurements to verify that assumption for this test.

| Hardware pair | T on control | T on target | sqrtX on control | sqrtX on target |
|---|---:|---:|---:|---:|
| Cairo 13–14 | .0264 | .2800 | .4993 | .0353 |
| Perth 0–1 | .0287 | .2552 | .4416 | .0358 |
| Perth 0–5 | .0299 | .2327 | .4075 | .0664 |
| Perth 3–5 | .0294 | .2679 | .4624 | .0429 |

Entries are predicted RMS differences over 240 nominal expectation values. The relative order agrees with the ideal placement test in all eight within-session comparisons. Three Cairo forecast entries beyond the physical interval [-1,1] were retained without clipping; none on Perth. These and nonzero residuals for nominal commuting placements limit the model. The JSON retains both order tables and the maximum contrast for each comparison. The four settings span two devices and share experimental and analysis assumptions.

Example held for future verification on a compatible Cairo session: prepare Y+ on q13 and Z+ on q14, read ZI. Applying sqrtX to q13 then CNOT predicts +.9693, whereas CNOT then sqrtX on q13 predicts −.0637. This cell was chosen by maximum predicted difference; no outcomes for those orders were used. Its magnitude is susceptible to selection and calibration drift. Test with freshly randomized, interleaved orders, identity and single-gate references on the same pair and verify the preparation/readout mapping. A different device requires its own compatible tables for a numeric prediction. This is a fixed, falsifiable forecast from an archived calibration; the ideal commutation relationships are standard quantum-circuit identities. No new interaction or conservation law is established.

Protocol 29982c82; source DOI 10.5281/zenodo.18759706. Run gate_order_forecast.py with the FIP-12 hardware archive; the receipt reproduced byte for byte. The code checks solve-based order differences against explicit inverses and records the Gram condition for each session.
