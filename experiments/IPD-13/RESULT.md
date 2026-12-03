# IPD-13 — Offline spectral ablation

| Setting | Weak D | Middle D | Strong D | Networks retaining both positive contrasts |
|---|---:|---:|---:|---:|
| original | 0.8028 | 0.4673 | 0.6612 | 4/4 |
| peak | 0.5221 | 0.4768 | 0.6106 | 2/4 |
| lower | 0.8023 | 0.4669 | 0.6612 | 4/4 |
| upper | 0.8012 | 0.4674 | 0.6612 | 4/4 |

Removing the peak band reduced weak-regime D in all four networks, reduced strong-regime D in three and increased it slightly in one, and increased middle D in three while reducing it on R12. The average middle improvement was small relative to the weak-regime loss. At the selected anchors, the valley still met both strict inequalities on R11 and R13. Both adjacent-band controls preserved the valley in four networks.

Peak-band removal discarded about 91–92% of test-record variance on average, compared with about 0.02–0.04% in the controls. The controls match bandwidth only. The result supports sensitivity to removing the dominant band, but cannot distinguish frequency specificity from removing most signal energy. The original-run D values matched IPD-10 to 1e-12, and all 48 means were reconstructed from 42 saved edge ranks each. Offline filtering and assumed channel ordering limit physical interpretation.
