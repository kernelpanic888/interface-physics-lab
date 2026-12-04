# IPD-32 — Frozen rule fails the final holdout criterion

| Configuration | Weak ΔD | Middle ΔD | Strong ΔD | Pass |
|---|---:|---:|---:|---|
| R17 | 0 | 0 | 0 | No |
| R18 | 0 | +.02225 | 0 | Yes |
| R19 | 0 | +.00980 | 0 | Yes |
| R20 | 0 | +.05967 | −.02300 | No |

The protocol requires both positive middle improvement and endpoint losses no greater than .02 in every configuration. R17 had no middle improvement. R20 exceeded the strong-regime tolerance by .00300. Overall IPD-32: 2/4, FAIL. Combined with IPD-31, the frozen rule passes 4/6, improves the middle in 5/6 and leaves all weak scores unchanged. These configurations belong to one apparatus and channel ordering remains assumed. No physical or cross-apparatus generalization follows.

All four archives matched publisher MD5 and extraction passed. Repeat-1 selections were pushed at 2490eeb before reading repeat 3 or topology for scoring. The verifier reproduced 96 blockwise stability means and 12 selections and recomputed each held-out D from stored ranks. The combined script separately rechecked all six decisions against the same threshold. Results, negative outcomes and archive SHA-256 receipts are retained.
