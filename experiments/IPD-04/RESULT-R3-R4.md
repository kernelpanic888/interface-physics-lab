# IPD-04 — R3 and R4, 2026-12-02

Archive: IPD-04-20261202T221910Z-14783.zip
SHA-256: a11c349b3b4c272283e9085c202d8c57816d0dbce561130c0a77af8521b3c7e5
Run commit: 06ebadeb491613ebdcc67df31abea9390ba5d0dd

Exit codes 0; 16 tests passed according to run.log; ZIP CRC verified. Original R3/R4/Structure MD5 matched expected values according to the run log. 13 source hashes per network. Independently recomputed all 36 sets of AUC, AP and oracle precision@42 from 13,608 edge scores, matching metrics.csv. Raw voltages not supplied for independent refitting or phase calculation.

## Prespecified primary criteria

| Network | AP zero | AP weak (5,10) | AP strong (50,100) | Coherence weak | Coherence strong | Result |
|---|---:|---:|---:|---:|---:|---|
| R3 | .114435 | .477764 | .395066 | .344352 | .946771 | 3/3 PASS |
| R4 | .132339 | .606366 | .304408 | .407673 | .963026 | 3/3 PASS |

Joint PASS. Conditional edge AP in weak interval exceeds zero and strong mean, and strong phase coherence exceeds weak mean, on both new configurations. This is a relative criterion, not proof of high absolute topology accuracy.

| Index | R3 conditional AUC / AP | R3 phase | R4 conditional AUC / AP | R4 phase |
|---:|---|---:|---|---:|
| 0 | .497945 / .114435 | .140937 | .539612 / .132339 | .155723 |
| 5 | .714923 / .567832 | .280701 | .761125 / .605825 | .265892 |
| 10 | .667021 / .387696 | .408003 | .803713 / .606908 | .549454 |
| 20 | .394487 / .142250 | .767036 | .561650 / .227170 | .839857 |
| 50 | .553571 / .369540 | .935019 | .676375 / .272218 | .950206 |
| 100 | .736891 / .420593 | .958523 | .685658 / .336598 | .975846 |

AP is nonmonotonic; descriptive Spearman between phase coherence and AP over five nonzero conditions is -0.3 (R3) and -0.5 (R4). Do not infer a causal synchronization mechanism. Both networks are configurations of the same apparatus. Assumed identity channel mapping, dependent edges, Hilbert phase proxy, sparse coupling grid, only one held-out recording per condition. No universal law or onset prediction established.

Reader v0.7 includes bilingual SVG measured-data plots, full metrics, four original graphs and the exact ZIP; all five earlier embedded archives preserved byte-for-byte. Full reader and result ZIP are not uploaded to Git in this commit.

Suggested next: IPD-05 test a local distinguishability score per physical edge versus phase coherence, controlling for graph distance and coupling, with new held-out networks and fixed protocol. Also resolve channel mapping from source metadata. Preserve all prior outcomes.
