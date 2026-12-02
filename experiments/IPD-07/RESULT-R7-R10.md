# IPD-07 — R7–R10, 2026-12-02 UTC

Archive: IPD-07-20261202T225711Z-15576.zip
SHA-256: 382073d38511aafb823a4db74f4575eee9ac578a907a3fb0523899b7ef2931fe
Run commit: 66cdbfacbf9649bb7ab6c10fb9fba4f1baf4c8b3

ZIP CRC passed; log reports 25 passed tests and both exit codes zero. Five archive MD5 values match saved Zenodo metadata; 76 input SHA-256 hashes. Independently reconstructed graph distances and local comparison sets and recalculated AUC, AP, precision@42, local D and mean edge PLV from 54,432 pair scores and 6,048 local rows across all 144 groups. Maximum numeric discrepancy 2.22e-16. All 42 physical edges eligible per network.

## Primary (repeat 3)

| Network | D5 | D20 | D100 | Weak minus middle | Strong minus middle |
|---|---:|---:|---:|---:|---:|
| R7 | .766236 | .497195 | .646451 | .269041 | .149255 |
| R8 | .816090 | .536517 | .683277 | .279573 | .146761 |
| R9 | .774273 | .495397 | .863900 | .278876 | .368503 |
| R10 | .713362 | .584413 | .618016 | .128949 | .033603 |

Primary joint PASS, 8/8 strict contrasts.

## Sensitivity (repeat 2)

| Network | D5 | D20 | D100 | Weak minus middle | Strong minus middle |
|---|---:|---:|---:|---:|---:|
| R7 | .736844 | .454678 | .700127 | .282166 | .245448 |
| R8 | .835361 | .477268 | .831135 | .358093 | .353868 |
| R9 | .717767 | .504601 | .891206 | .213166 | .386605 |
| R10 | .747046 | .591006 | .647698 | .156040 | .056691 |

Sensitivity joint PASS, 8/8 strict contrasts. Shared training repeat 1; not independent of primary.

## Means across four networks, conditional method

| Nominal index | D repeat 3 | D repeat 2 | Edge PLV repeat 3 |
|---:|---:|---:|---:|
| 0 | .557430 | .550150 | .103974 |
| 5 | .767490 | .759255 | .466929 |
| 10 | .575114 | .613195 | .804986 |
| 20 | .528381 | .506888 | .961303 |
| 50 | .633477 | .616675 | .983659 |
| 100 | .702911 | .767541 | .992201 |

Prespecified contrasts replicate the post hoc R1–R6 pattern on four unused configurations. This demonstrates nonmonotone detectability for this method and dataset, not a universal physical law or a precise continuous minimum. D is label-dependent ranking, not a standalone detector. Same apparatus, assumed node-column mapping, dependent edges, shared training, sparse nominal coupling grid; raw voltage files absent for independent refitting or phase calculation. PLV aggregate checks do not establish causal mechanism. No onset prediction.

Next: resolve mapping; test a denser fixed grid on unused networks with comparison methods and sensitivity to lag and regularization, distinguishing physical from estimator-specific effects. Reader v0.10 locally preserves eight previous archives byte-for-byte, includes the exact ninth ZIP, bilingual SVG and two original figures. Full HTML and archives remain separate from this commit; browser rendering not verified.
