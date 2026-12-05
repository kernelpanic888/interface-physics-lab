# IPD-84 — The reported acquisition filter disrupts the nominal physical gate

Mean simulated D across ten configurations.

| Filter | K=0 | .05 | .10 | .50 | 1 |
|---|---:|---:|---:|---:|---:|
| None | .48700 | .86534 | .64451 | .93112 | .85003 |
| Forward | .48673 | .84911 | .61029 | .92973 | .85242 |
| Forward/backward | .49045 | .84331 | .59323 | .92944 | .85502 |

The filter deepens the numerical dip at K=.10, while the half-phase margins remain essentially unchanged. At K=0 the median voltage RMS drops from 1.890 to 1.752 or 1.630 (measured median 1.411). The nine-sample weak-equation error rises from .000686 to .491 or .501; the median nominal proxy gate now admits >99.9% of the trace, consistent with the direction of the real-data gate failure in IPD-78. A physical equation for the unfiltered state cannot be used unchanged on filtered voltage in this diagnostic. This effect does not resolve the experimental signed phase-margin discrepancy or establish the exact filter implementation.

Source: acquisition specification, Vera-Avila et al., DOI 10.1016/j.dib.2019.105012; preserved source schematic audit documents the filter. Replayed 50 raw cases, rechecked all 150 ranks and D values, retained waveform/phase summaries and input hashes.

Next test a regularized inverse of each candidate filter on simulated filtered and real zero-index recordings. Use graph-free waveform and equation residuals to judge compatibility before transferring an inverse to coupling data.
