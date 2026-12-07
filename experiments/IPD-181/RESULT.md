# IPD-181 — Core-state matching does not reproduce the dip on the conditional star mapping

The complete R_55.zip was downloaded and its published MD5 bf3be10dfe6cf0c2c2d9339c17626852 matched. All 606 data members were read in full (ZIP CRC validation), eligible and hashed. All 610 archive entries matched the expected inventory including directories. The phase-only selection and source hash were committed before calculating the new D scores (see commit immediately before this result). All six repeat/direction groups have distinct, correctly ordered ordinal anchors within the frozen .05 core-order tolerance. The direction remains provisional from the archive description.

| Repeat / direction | Selected ordinal W/M/S | Conditional D W/M/S (hub column 1) |
|---|---|---|
| 1 ascending | 4/45/101 | .94/1.00/.90 |
| 1 descending | 160/154/102 | 1.00/1.00/.82 |
| 2 ascending | 18/44/101 | 1.00/1.00/.88 |
| 2 descending | 165/155/102 | 1.00/1.00/.74 |
| 3 ascending | 1/49/100 | 1.00/1.00/1.00 |
| 3 descending | 197/149/102 | .90/1.00/.92 |

Zero of six primary matched groups have a strict middle trough. Under the conditional first-column hub assumption every selected middle score is 1.00. All supported records were scored as specified:

| State support | Records | Mean D (hub 1) | Mean core order | Mean two-phase gate fraction |
|---|---:|---:|---:|---:|
| Weak | 66 | .9545 | .2447 | .0000 |
| Middle | 27 | 1.0000 | .8513 | .0187 |
| Strong | 250 | .9822 | .9639 | .4572 |

The selected middle states rarely pass the six-node antipodal grouping gate, which is common at strong states. This contrasts with the original qualitative middle-state characterization. The strong gate is not sufficient for edge recognition failure in the conditional primary mapping. Across all six possible hub labels the strict trough counts are 0,1,1,5,1,1 out of six groups. It would be invalid to select column 4 because its result resembles the original effect, or column 1 because its score is high. The paper identifies physical N1 as hub but does not prove its supplied data column. The physical mapping must be independently established.

All 343 supported records and six hub-label scores, 606 phase rows, selections and full archive hashes retained in results/IPD-181-star-state-match. Full archive locally at outputs/ipd180/R_55.zip. Reproduce with scripts/check_ipd181.py <archive> phase, then score. Source [Zenodo 14146078](https://doi.org/10.5281/zenodo.14146078), [Leyva et al. 2012](https://doi.org/10.1103/PhysRevLett.108.168702).

Next: inspect the other four resistance conditions (fixed state matching, no selection by D), and seek source confirmation of the mapping and exact sweep split. No hardware mechanism or universal law established.
