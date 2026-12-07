# IPD-183 — Cross-resistance frequency ranking reinforces a candidate but does not verify mapping

Partial ZIP acquisition retrieved all 22 endpoints of the available folders for the four resistance settings, each with matching CRC and size. R60/R65/R75 contain three complete 202-member folders; R70 contains only Exp_2 and Exp_3 (408 directory entries). Missing Exp_1 is preserved as an archive-coverage limitation. These partial ZIP acquisitions do not verify the full advertised archive MD5.

| Resistance | FFT: column 1 highest | Crossing: column 1 highest | Crossing ratio range | Frozen identification |
|---:|---:|---:|---:|---|
| R55 (IPD-182) | 11/12 | 12/12 | 1.135–1.198 | fails |
| R60 | 12/12 | 12/12 | 1.078–1.152 | fails |
| R65 | 12/12 | 12/12 | 1.011–1.039 | fails |
| R70 | 8/8 | 8/8 | 1.011–1.035 | fails |
| R75 | 12/12 | 11/12 | 1.004–1.022 | fails |

Column 1 is highest in 110/112 metric/window comparisons across all five resistance conditions. These are correlated measurements and cannot be treated as independent trials. Not one ratio meets the frozen 1.2 lower threshold. Hence the directional evidence is substantial but the source's absolute natural-frequency ratio is not recovered. The physical column assignment remains unverified. Do not choose column 4 from the earlier D results or declare the column 1 candidate proven. Additional independent calibration or original channel assignment is required.

Next use full R60/65/70/75 scans to test state-matched troughs under every hub label, with column 1 retained as the conditional primary, before comparing across resistance settings. The possible relationship between oscillator dynamical regime and observability can then be assessed without treating nominal coupling index as transferable.

Reproduce fetch_ipd183.py and check_ipd183.py. Original ranges, inventories and data retained locally in outputs/ipd183; frequency.json includes all hashes and frequency vectors. [Original experiment](https://doi.org/10.1103/PhysRevLett.108.168702) · [Dataset](https://doi.org/10.5281/zenodo.14146078).
