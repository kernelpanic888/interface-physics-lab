# IPD-103 — A narrow stable exchange-symmetric window is found

23 of 40 fine-grid K values were accepted (.421–.443). At K=.434 and .435, the largest nontrivial Floquet modulus is below one, whereas adjacent sampled points are unstable.

| K | Largest nontrivial modulus | Threshold crossings (two nodes, full period) |
|---:|---:|---:|
| .432 | 1.07980 | 4 |
| .433 | 1.07765 | 4 |
| .434 | .76542 | 8 |
| .435 | .30838 | 8 |
| .436 | 1.11048 | 8 |
| .437 | 1.84507 | 8 |

The stable sampled branch has the expected pi fundamental and near-zero second-harmonic phase difference. Doubling the number of crossings marks the appearance of an additional short activation interval in each oscillator, coincident with the stability change. The orbit at .434 meets closure criteria despite a nonconverged solver flag. All attempts preserved; no accepted nontrivial orbit was found after .443 within this continuation method.

The result is a candidate physical mechanism in the nominal two-oscillator motif. It does not establish the physical cause in the 28-node measured network, and the actual potentiometer calibration is unknown. Next integrate directly from perturbed accepted orbits at .433,.434,.435,.436 to verify attraction/repulsion independently of the calculated Floquet multipliers, using phase-invariant Poincare return distances.
