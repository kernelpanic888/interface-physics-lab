# IPD-91 — Transplanting strong phase groups partially restores middle distinguishability

Means across all 20 configurations, matched half-residual mixtures. Random averages four count-matched masks per configuration.

| Recipient | Edit | D | ΔD | Train phase margin | Test phase margin |
|---|---|---:|---:|---:|---:|
| Middle | Original | .49646 | — | −.08199 | −.12979 |
| Middle | Strong group transplant | .59019 | +.09373 | +.09231 | +.22015 |
| Middle | Random | .51549 | +.01903 | −.01994 | −.01042 |
| Strong | Original | .63342 | — | +.15923 | +.30578 |
| Strong | Middle group transplant | .51393 | −.11949 | −.06198 | −.17389 |
| Strong | Random | .52240 | −.11103 | +.04300 | −.00909 |

Middle transplant improves D in 17/20 cases and beats the average random mask in 17/20. Strong transplant lowers D in 19/20, but random masks do so too (71/80); the mean difference between transplant and random is small at strong. The transplanted middle phase margin changes sign, yet D remains below the original core-only result. Per-channel Fourier powers are fixed, and masks change phase relations rather than energy. This supports a contribution of the phase allocation to the observed recovery, without proving a unique physical cause. Edits use each record separately and cannot be treated as physical interventions.

All 40 unedited baselines replayed, 240 rank vectors and D values and mask counts independently checked. Next test continuous relative phase rotations rather than only binary polarity, matching the donor's principal complex phase direction and comparing with angle-permuted controls. Quantify whether residual phase relations beyond polarity account for further recovery.
