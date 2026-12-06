# FIP-18 — Can we predict which named reading is more stable when the gate changes?

The second tensor factor is read along X (IX) and Z (IZ). For the ideal ZX rotation, IX commutes with the generator while IZ rotates; for ZZ their roles reverse. The comparison uses the authors' independently named gate designs, with zero fitted weights or parameters. The ideal-angle forecast uses U†AU at n × 0.5 radians and contracts its Pauli coefficients against the measured zero-step reference. A zero-drift forecast simply reuses that reference. This tests a consequence of known quantum dynamics on previously studied data.

| Gate | Repeats | IX drift | IZ drift | RMSE predicting IX | RMSE predicting IZ |
|---|---:|---:|---:|---:|---:|
| RZX | 1 | .0123 | .1777 | .0123 | .0238 |
| RZX | 3 | .0304 | .7230 | .0304 | .0687 |
| RZX | 5 | .0388 | 1.1917 | .0388 | .0768 |
| RZZ | 1 | .1704 | .0514 | .0371 | .0514 |
| RZZ | 3 | .5408 | .1072 | .0753 | .1072 |
| RZZ | 5 | .8144 | .1322 | .0976 | .1322 |

Drift is the RMS difference from the reference over 16 preparations and is also the error of the unchanged-reference forecast. The six relative orderings match. For each rotating observable the zero-fit rotation forecast improves over reusing the reference. For each commuting observable the two forecasts coincide. The fixed IX passed the absolute 0.05 criterion at every RZX repeat count. The fixed IZ failed it at every RZZ count, including one repeat (.0514); all signed row values and prediction errors are recoverable from the archived audit receipt and original reference.

The reversal shows why one intrinsically quiet detector axis alone cannot account for this ranking on both gates under identical reference and readout assumptions. Actual pulse implementations and errors also change between gate families. No matched noise intervention or independent calibration identifies the cause of the residual drift. Six comparisons share one device and a preparation set. The inferred quantity is a dimensionless nominal spin-component expectation. No new conserved charge or rule for the emergence of an interaction is established.

Protocol 3915be98; source DOI 10.5281/zenodo.18759706. Run axis_switch_audit.py with the hardware ZIP as its argument. A repeat produced byte-identical JSON. The next independent test needs the same two labeled rotations and calibrated single-factor X/Z readings on another recording, with a preparation ensemble exciting the rotating quadrature. Archived studies lacking that design cannot serve as direct replications.
