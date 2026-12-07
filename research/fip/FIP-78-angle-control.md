# A one-step effective angle improves repeated-gate forecasts with the axis fixed

This reanalysis of Liu et al.'s IBM Perth q3/q5 hardware archive (https://doi.org/10.5281/zenodo.18759706) freezes the intended Pauli generator and fits a scalar attenuation in both models. Only the alternative can vary the angle. At one step the nonidentity gain is fitted analytically for each angle, clipped to [0,1]; a scalar minimization and coarse grid check choose the effective angle. The 3- and 5-gate expectation tables do not enter the fit. Readout and preparation gauges assign the same reference error to different parts of the model.

| Gate | Gauge | Angle, rad | Three repeats RMSE fixed / fitted | Five repeats RMSE fixed / fitted |
|---|---|---:|---|---|
| RZX | readout | .5317 | .0447 / .0338 | .0669 / .0413 |
| RZX | preparation | .5396 | .0535 / .0473 | .0731 / .0564 |
| RZZ via CNOT | readout | .5476 | .0748 / .0664 | .1001 / .0888 |
| RZZ via CNOT | preparation | .5488 | .0729 / .0669 | .0954 / .0857 |

The fixed angle is 0.5 rad. At RZX, five repeats and nominal readout, the top 60 predicted-disagreement cells had RMSE .1140 fixed and .0442 fitted. Both models used the same reference, Pauli axis and number of attenuation parameters. All eight aggregate comparisons and all eight top-quartile comparisons descriptively favored allowing the angle to vary. Cells are expectation values, not independent shot outcomes. Gauges reuse the same measurements. No confidence level or separate direct metrology of the physical angle is available from this comparison. The top quartile uses model disagreement alone; this is a retrospective reanalysis of previously studied tables. The effective-angle setting could absorb other errors. A future acquisition should independently measure or impose the offset and reserve the repeated circuits for validation.

To reproduce, place angle_gain_control.py, generator_angle_audit.py and commutant_audit.py in one directory with sources/zenodo18759706/hardware_demonstration_data.zip below it. The imported archive helper verifies SHA-256. Run angle_gain_control.py with NumPy and SciPy. Every predicted, observed and ranked cell is in the JSON receipt.
