# IPD-72 — A nominal circuit network reproduces a dip without negative mean half-phase margin

Means over R11–R20, two independent initializations per K for phase measures and train/test for D. No mapping from nominal K to hardware index was fitted.

| K | D | Core peak (Hz) | Half power fraction | Half moment 1 | Half moment 2 | Half phase margin |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | .48700 | 1112.85 | .06301 | .16351 | .17608 | .00440 |
| .05 | .86534 | 1120.00 | .18682 | .17124 | .73769 | .03446 |
| .10 | .64451 | 1121.65 | .41429 | .20275 | .82148 | .15642 |
| .15 | .72401 | 1122.00 | .46717 | .24586 | .88379 | .23184 |
| .20 | .78379 | 1122.30 | .47732 | .30498 | .85190 | .24979 |
| .30 | .89347 | 1122.80 | .47042 | .35603 | .87349 | .26061 |
| .50 | .93112 | 1122.80 | .44683 | .41741 | .86150 | .28115 |
| .75 | .89339 | 1121.10 | .27331 | .62995 | .79551 | .18682 |
| 1 | .85003 | 1117.60 | .16623 | .75788 | .81846 | .11095 |

An interior dip below both K=.05 and K=1 occurs in all ten configurations. At K=.10 the mean D falls by .22083 relative to K=.05, then recovers at higher K. The half-frequency feature and two-group signature arise from the nominal dynamics, yet the mean signed half-phase margin is positive throughout the sampled grid; the negative experimental middle margin is not reproduced. This identifies a candidate physical model capable of generating a similar recognition curve, but the detailed mechanism and experimental correspondence are unresolved. The model has identical deterministic oscillators and no acquisition or hardware calibration.

Recomputed all 90 rank vectors and means from retained scores; all 190 graph/raw-array hashes checked. Exact graph and initial states retained in Git; 180 reproducible raw simulated voltage files retained locally in data/raw/ipd72. Next test the same core/half-band ablation on the simulated dip at K=.05,.10,.50,1, and check sensitivity to numerical step size before interpreting the correspondence.
