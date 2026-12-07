# IPD-188 — R17's persistent high-gain two-phase state and fluctuating ranking

The preserved R17.7z matches published Zenodo MD5 c7a431e96acddd2b0cb5ea372bbd073b. All 303 records (101 settings, three archived repeats) were extracted member-by-member with successful 7z CRC checks, finite 30,000×28 data, hashes retained. All six original IPD-185 anchor features and D values replayed within 1e-12 before extending analysis.

| Setting | D repeat 1 | D repeat 2 | D repeat 3 | Mean gated two-phase fraction |
|---:|---:|---:|---:|---:|
| 0 | .543 | .487 | .518 | .000 |
| 5 | .723 | .744 | .692 | .000 |
| 15 | .703 | .576 | .614 | .037 |
| 20 | .624 | .695 | .746 | .301 |
| 25 | .658 | .662 | .692 | .469 |
| 50 | .795 | .796 | .823 | .986 |
| 80 | .692 | .786 | .726 | 1.000 |
| 90 | .594 | .856 | .569 | .968 |
| 95 | .582 | .705 | .574 | 1.000 |
| 100 | .749 | .730 | .797 | 1.000 |

The previously unused repeat 2 does have a strict 5/20/95 trough, unlike repeats 1 and 3. Mean D across 90..100 is .651/.758/.684 across repeats. Thus R17's weak recovery at 95 is not invariant across settings or repeated sweeps. The same phase gate is nearly continuously satisfied in the strong region while D fluctuates.

| Strong comparison | D | Core order | Half first | Half second | Gate | Effective rank |
|---|---:|---:|---:|---:|---:|---:|
| Other original graphs at 95, 38 records | .7752 | .9857 | .2416 | .9707 | .7819 | .0280 |
| R17 at 90..100, 33 records | .6974 | .9765 | .1277 | .9640 | .9557 | .0293 |

R17 retains a lower first moment and stronger two-phase gate occupancy than the other strong-anchor records, consistent with a persistent balanced subharmonic grouping. The effective rank and regularized condition numbers are similar. However D can recover (e.g. at 100) despite a gate fraction of one. Therefore the phase gate by itself does not determine edge ranking, and the R17 exception cannot be explained uniquely by that feature. Further distinguish the spatial assignment and graph-mode energy of the subharmonic signal across the full R17 sweep and evaluate on independent repeats. This is retrospective diagnostic evidence from one physical apparatus; channel mapping and calibrated actual coupling remain unresolved.

Reproduce with scripts/check_ipd188.py in clean output directory. All 303 hashes and metrics and archive/graph hashes are in results/IPD-188-R17-full. Source [Zenodo 3521009](https://doi.org/10.5281/zenodo.3521009).
