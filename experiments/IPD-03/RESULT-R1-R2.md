# IPD-03 — R1 and R2, 2026-12-02

Run commit 72feac2a55309faa76227539463e085a669ec13b for both runs; 28 nodes, 42 true edges, 378 candidate pairs; one-based undirected edge list. Mapping between channels and node IDs is assumed, not independently verified. Train repeat 1, test repeat 3, lag 2, ridge 0.01. Both ZIP CRC checks passed. All 36 sets of AUC, AP and precision@42 independently recomputed from 13,608 edge scores and agree with metrics.csv. 13 source hashes per run.

- IPD-03-R1-20261202T214942Z.zip SHA-256: 6424683dee36f2ad05cd7bc826e22bf2eb5466553260ba0e4c4ae7033ffb8d3e
- IPD-03-R2-20261202T214945Z.zip SHA-256: 58082a5b1eb1fa0ca90ffd4ecd94a581c4baf175337f13e735e06f263e6c26e4

## All AUC / AP pairs

| Index | R1 correlation | R1 pairwise | R1 conditional | R2 correlation | R2 pairwise | R2 conditional |
|---:|---|---|---|---|---|---|
| 0 | .5243/.1208 | .5361/.1239 | .5558/.1414 | .4889/.1308 | .5376/.1499 | .5712/.1546 |
| 5 | .5608/.2347 | .5306/.1943 | .6186/.4290 | .5468/.3164 | .4247/.2101 | .8132/.5769 |
| 10 | .7076/.2707 | .5542/.2373 | .6779/.3827 | .6633/.3151 | .6272/.2278 | .7124/.4071 |
| **20** | .7409/.2444 | .6114/.1992 | .5800/.2565 | .5889/.1789 | .5670/.1515 | .3817/.1460 |
| 50 | .7602/.2733 | .6245/.1450 | .5865/.1989 | .6760/.2519 | .6198/.1569 | .6543/.3091 |
| 100 | .7677/.3023 | .6897/.1742 | .7141/.2227 | .7473/.2390 | .7260/.1982 | .6787/.2043 |

Primary conditional AUC >= .8 and AP above both baselines at index 20 fails for both networks. R1 conditional AP exceeds both baselines but AUC fails; R2 both fail. Prevalence 42/378=.1111. At index 5 R2 conditional ranks 25 of 42 true edges in oracle top-42; at index 20 only 8. This is post hoc, not a primary success. R1 conditional at index 5 fails AUC threshold.

First execution failed before scoring due to 42x2 edge-list format; amendment in protocol and 72feac2 preserved. No scoring parameters changed in that amendment.

Possible follow-up IPD-04: freeze method and test additional networks at prespecified coupling levels; independently measure synchronization and its association with topology distinguishability. Do not select coupling level using test labels. Current results do not demonstrate synchronization as the mechanism. Partial observability, model mismatch and incorrect channel mapping remain alternative explanations.

No raw voltage or original topology files supplied for independent refitting. Dependent edges; oracle K uses known edge count. No causal or onset claim. Reader v0.6 locally embeds both original archives, all 12 plots and full tables; not uploaded to Git in this commit.
