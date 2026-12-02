# IPD-05 — R5 and R6, 2026-12-02

Archive: IPD-05-20261202T223201Z-15033.zip
SHA-256: 15fa5eb1c7c459f60030ed0827a7743746a9539405ccfce938737c7c74e4d444
Run commit: 5ec514dd1f2f4817d4e724cdab544d300af723c1

ZIP CRC passed; experiment and tee exit codes 0; all 19 unit tests passed according to run.log. Archive MD5 values matched expected values according to the log. Both networks: 28 nodes, 42 physical edges, all 42 eligible, 378 candidate pairs; one-based undirected edge list. Recomputed graph distances, local candidate sets, local ranks, mean D, mean PLV from exported local rows, AUC, AP and oracle precision@42 for all 36 condition/method groups, using 13,608 pair scores and 1,512 local evaluations. Maximum numerical metric difference 2.22e-16. Raw voltages not available for independent PLV computation or model refitting.

## Prespecified criteria
| Network | D zero | D weak | D strong | PLV weak | PLV strong | Passed |
|---|---:|---:|---:|---:|---:|---|
| R5 | .484391 | .683840 | .622664 | .646632 | .984766 | 3/3 |
| R6 | .541330 | .569817 | .668769 | .687355 | .987042 | 2/3 |

Joint FAIL: weak above zero and strong more phase-locked in both networks, but weak above strong only on R5. R6 is a counterexample to the prespecified local-window hypothesis. IPD-04 measured global AP on R3/R4; IPD-05 measures local D on R5/R6, so do not attribute difference uniquely to scale rather than graph/configuration or metric.

## Conditional method
| Index | R5 D | R5 PLV | R5 AUC/AP | R6 D | R6 PLV | R6 AUC/AP |
|---:|---:|---:|---|---:|---:|---|
| 0 | .484391 | .074205 | .509425/.123156 | .541330 | .102795 | .555981/.149458 |
| 5 | .777532 | .481590 | .796485/.559043 | .603754 | .516438 | .617914/.430578 |
| 10 | .590148 | .811675 | .563917/.351636 | .535881 | .858273 | .580499/.229656 |
| 20 | .542582 | .960901 | .572066/.302629 | .440330 | .969411 | .464923/.190476 |
| 50 | .555125 | .980829 | .569870/.163028 | .665701 | .984371 | .645266/.281812 |
| 100 | .690203 | .988703 | .692673/.405842 | .671837 | .989713 | .722080/.311531 |

Similar aggregate PLV does not establish equivalent local detectability or a causal role of topology. D is label-dependent evaluation, not a deployable detector. Mapping assumed; edges dependent; same apparatus; sparse coupling grid; one held-out recording per condition. No universal law or onset prediction.

Proposed follow-up: exploratory comparison of graph features (shared neighbors, cycles, alternative paths) across R1–R6, with a fixed subsequent test on unused networks. Compare local and global metrics on the same networks before inferring scale effects. Do not infer onset prediction from static coupling sweep.

Reader v0.8 locally preserves all six previous embedded ZIPs byte-for-byte, includes the seventh exact ZIP, four original graphs, bilingual conceptual and measured SVGs, all 36 metric rows. Full reader and archives not committed here.
