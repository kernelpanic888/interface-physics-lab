# IPD-78 — Direct transfer of the nominal y-only equation fails

Mean across ten configurations; the coefficient score is calculated once on training repeat 1 and reused for both held-out equation-error checks. The raw baseline D is a held-out deletion score, not the same scoring procedure.

| Anchor | Window | Nominal physical D | Raw baseline D | Proxy coverage | Held-out relative error |
|---|---:|---:|---:|---:|---:|
| Weak | 9 | .47625 | .79672 | 1.00000 | 1.13216 |
| Middle | 9 | .41496 | .49317 | 1.00000 | 1.29383 |
| Strong | 9 | .46893 | .66719 | 1.00000 | 3.17859 |
| Weak | 13 | .47744 | .79672 | 1.00000 | 1.13211 |
| Middle | 13 | .41571 | .49317 | 1.00000 | 1.29992 |
| Strong | 13 | .46934 | .66719 | 1.00000 | 3.21457 |

The nominal branch proxy admits all training rows here, so the all-row and proxy coefficient scores coincide. The transfer does not reproduce the successful simulated recovery. The 2021 related study explicitly notes that the measured acquisition requires additional modeling. No mapping, measurement gain or parameter adjustment was made. The physical interpretation of the real dip remains open.

All 90 recording and ten graph hashes, 120 coefficient/score arrays and 240 evaluation rows retained. Next audit the real waveform's scale, offset, derivative distribution and polarity against the simulated voltage at all anchors, including index zero. Determine whether a simple acquisition-scale discrepancy can explain the inactive branch proxy failure before choosing a calibration procedure independent of graph labels.
