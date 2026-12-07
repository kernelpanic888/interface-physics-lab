# IPD-180 — Independent six-circuit star does not show the original ordinal dip at R55

Source: Leyva et al., 2012, six analog Rössler circuits with N1 central and N2–N6 leaves, distinct experimental setup from the original 28-node records. The record Zenodo 14146078 identifies the five resistance conditions and upward/downward sweeps. The actual R_55.zip central directory contains 610 entries, including 3 folders each containing exactly 202 Muestra_1..202.dat members. This differs from the metadata's ST naming. We retrieved only 24 frozen members by byte range and validated ZIP CRCs and lengths; no full archive checksum assertion. All records have six numeric columns and 100,000 rows. The source diagram and text identify N1 as hub and six DAQ channels, but do not independently establish the column ordering of the supplied files. First-column hub is a conditional primary label, and all six label possibilities are reported.

| Ordinal | Mean D (hub column 1) | Core order | Half-band second moment | Two-phase gate fraction |
|---:|---:|---:|---:|---:|
| 1 | 1.000 | .238 | .319 | .000 |
| 6 | .840 | .211 | .335 | .000 |
| 21 | 1.000 | .224 | .348 | .000 |
| 96 | .940 | .981 | .846 | .698 |
| 202 | .973 | .213 | .318 | .000 |
| 197 | .873 | .243 | .340 | .000 |
| 182 | 1.000 | .207 | .334 | .000 |
| 107 | .967 | .981 | .824 | .657 |

Three folder records per ordinal, equal-record means. Strict ordinal trough at 21 against 6 and 96: 0/3. At 182 against 197 and 107: 0/3. Some other assumed hub labels yield troughs (all retained); the analysis must not choose the physical mapping on the basis of these scores. The strong two-phase gate fraction does not imply recognition loss for the first-column star. The ordinal middle points are low core-order states; they are not equivalent to the original 28-node intermediate states. Thus there is no reproduction at these ordinal anchors, and the conditional strong result suggests phase grouping alone is insufficient. It is not a direct test of equal incoming coupling or measured physical intervention.

Next: freeze a core-order state criterion using the original 28-node data and retrieve the remaining selected R55 ordinal coverage to locate matching intermediate states without viewing D. Include resistance condition variation and the ascending/descending comparison, subject to dataset coverage. Verify column mapping with the authors/source before a definitive graph-level claim.

Reproduce with fetch_ipd180.py and check_ipd180.py. Original data payloads, compressed ranges, paper and metadata retained locally in outputs/ipd180; inventory and hashes in results/IPD-180-external-star. Record metadata copied to evidence/sources/zenodo-14146078/record.json. [Source dataset](https://doi.org/10.5281/zenodo.14146078) · [Experiment](https://doi.org/10.1103/PhysRevLett.108.168702). CC BY 4.0 data credit: Jesus Ricardo Sevilla Escoboza, Inmaculada Leyva Calleja, Irene Sendiña Nadal, Javier Martin Buldú.
