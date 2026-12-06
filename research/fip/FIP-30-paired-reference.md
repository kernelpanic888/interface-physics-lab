# FIP-30 — Paired baseline for stabilizer predictions on Perth

In nominal product-Pauli coordinates, conjugating the target by X leaves an RZX unitary and a +X target preparation invariant. IY and IZ reverse sign. For RZZ the corresponding target conjugation is Z, the fixed target preparations are ±Z, and the odd readouts are IX and IY. Thus a covariant channel gives zero expectations in these cells under the ideal preparation and readout assumptions. All four available first-qubit preparations were used. Tests of the ideal readouts passed for 1, 3 and 5 nominal operations. For the hardware comparison, n=0 is the measured Gram reference, indexed by the very same preparation and readout, reused at all counts. Matched settings do not imply simultaneous or drift-free calibration.

| Gate | n | in→in | in→out | out→in | out→out | paired change within ±.05 | RMS change | +Y control RMS change |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| RZX | 1 | 3 | 1 | 1 | 3 | 8/8 | .0161 | .2335 |
| RZX | 3 | 3 | 1 | 3 | 1 | 6/8 | .0471 | .7763 |
| RZX | 5 | 1 | 3 | 3 | 1 | 2/8 | .0762 | 1.1958 |
| RZZ | 1 | 11 | 1 | 1 | 3 | 13/16 | .0325 | .2574 |
| RZZ | 3 | 6 | 6 | 2 | 2 | 8/16 | .0787 | .8023 |
| RZZ | 5 | 5 | 7 | 2 | 2 | 6/16 | .1182 | 1.1674 |

“In” means the individual measured expectation has magnitude ≤.05. The paired-change criterion instead compares two signed expectations. RZX at n=5 illustrates the distinction: four of eight cells outside the band at baseline and four at five applications, but three entered and three exited. A constant count can hide changes of the individual signals. For RZZ the outside count rose from four to nine out of 16. The RMS changes are smaller in the predicted subset than the +Y control in each family/count. That control is a different preparation and no statistical independence, unique noise mechanism or exact physical invariant follows.

Zero-compatible expectations concern the symmetry of the complete preparation-operation-readout chain. Biases in a Gram control demonstrate that a nonzero reading can already exist without the target operation. Baseline subtraction also does not isolate a gate defect: an ideal gate may rotate a pre-existing off-axis error or readout error into a measured channel. The use of a different device from FIP-29 does not retroactively calibrate Brisbane. There is no shot-level covariance here. A decisive test uses independently characterized preparations and conjugate measurements, gate/identity schedules interleaved in time, and untouched repeated trials.

Protocol 4b791b38; source DOI 10.5281/zenodo.18759706. All 120 selected and control records (including repeated references) are in paired_stabilizer_result.json. Run paired_stabilizer.py on the FIP-12 archive, then plot_paired_stabilizer.py. A second calculation reproduced the receipt exactly.
