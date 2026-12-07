# IPD-179 — The stable cluster trough is robust; the original middle anchor is not

All 128 additional weak-anchor integrations completed. The 32 regular-graph additive/normalized trace pairs agree byte for byte. Combine these new outcomes with the frozen IPD-177/178 results; each mean below is over eight candidate/seed pairs. A strict trough requires both weak anchors and the strong anchor to have larger D within a matched run.

| Coupling | Resolution | Graph | .01 | .02 | .06 | .20 | .285 | Strict trough .06 / .20 |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| Additive | 16 | Regular | .5552 | .6358 | .6161 | .2292 | .7691 | 2/8 / 8/8 |
| Additive | 16 | Heterogeneous | .5965 | .6414 | .5694 | .4809 | .6601 | 5/8 / 7/8 |
| Additive | 32 | Regular | .5863 | .6761 | .6533 | .2292 | .7035 | 3/8 / 8/8 |
| Additive | 32 | Heterogeneous | .5441 | .6299 | .5790 | .5193 | .6412 | 4/8 / 5/8 |
| Normalized | 16 | Regular | .5552 | .6358 | .6161 | .2292 | .7691 | 2/8 / 8/8 |
| Normalized | 16 | Heterogeneous | .5617 | .6607 | .5545 | .2247 | .6937 | 4/8 / 8/8 |
| Normalized | 32 | Regular | .5863 | .6761 | .6533 | .2292 | .7035 | 3/8 / 8/8 |
| Normalized | 32 | Heterogeneous | .5442 | .6283 | .6141 | .2274 | .6969 | 2/8 / 8/8 |

An exact attracting exchange-cluster regime at .20 gives a reproducible trough in these controlled synthetic graph conditions, particularly with equal total incoming gain. The previously nominated .06 middle-gain setting does not give a robust strict trough. Thus the existence of the synthetic mechanism does not reproduce the measured nominal middle anchor or establish a mapping from model gain to hardware. The .20 D values are scored on nearly degenerate columns and should be interpreted cautiously: the graph can no longer be resolved within an identical group from its trajectory alone. The two weak anchors used separate dyad-orbit initialization, not a ramp; model/seed/resolution outcomes are not independent physics replicates.

The next major step should test the same frozen edge-discrimination measure on an independently acquired physical network with independently recorded adjacency and coupling sweep, and verify whether coherent clustering occurs at the actual dip. No further adjustment of the nominal middle gain based on these synthetic outcomes is justified. The original hardware intervention remains open.

Reproduce with scripts/check_ipd179.py and existing IPD-177/178 numerical receipts. All new metrics, graph and initial files, source hashes and simulated trace hashes retained in results/IPD-179-weak; raw traces in data/raw/ipd179.
