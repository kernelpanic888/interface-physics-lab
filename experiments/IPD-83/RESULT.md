# IPD-83 — Ascending history preserves a simulated valley but not the experimental phase reversal

All ten graphs complete 101 nominal K values and two independent continuous ramps. Mean selected index results:

| Index | Simulated ramp D | Half-phase margin | Half phase moment 2 |
|---:|---:|---:|---:|
| 0 | .51704 | .00239 | .16913 |
| 5 | .87274 | .02220 | .74137 |
| 10 | .70764 | .15355 | .82887 |
| 15 | .71273 | .22443 | .88874 |
| 20 | .73623 | .25158 | .84905 |
| 25 | .84918 | .28184 | .87039 |
| 50 | .89985 | .30321 | .86221 |
| 95 | .86530 | .15721 | .83340 |

The mean interior minimum within 5–95 is index 11, earlier than the measured minimum 18 in IPD-69. At 20 the ramp D is below both 5 and 95 in all ten networks. The mean half-phase margin remains positive in the sampled middle region; its minimum within 5–95 is at 5. The measured negative phase margin near 16 does not appear. Continuous history changes the nominal curve but is insufficient to reproduce the signed phase reversal. The assumed per-step transient is .5 s, and the physical index-to-K mapping is uncalibrated.

All 1,010 ranks and D values independently reconstructed from saved scores, 2,020 raw simulation files retained locally with input hashes. Original graph and initial states retained. The source figure/supplement audit and IPD-84/85 show that the reported acquisition filter affects equation fitting but not the simulated phase margin appreciably. Next introduce oscillator-specific time scales derived exclusively from real zero-index individual peak frequencies (no graph-based calibration) and compare the ramp phase margin and D against both homogeneous and measured curves. This tests physical frequency heterogeneity, with other model coefficients fixed.
