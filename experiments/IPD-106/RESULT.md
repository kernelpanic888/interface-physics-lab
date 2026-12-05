# IPD-106 — Seeded dyad phase groups do not persist in full nominal graphs

Means across all twenty graphs and two independently seeded recordings. Measured group initialization:

| Nominal K | D | Half-phase margin | High-mode share | Group agreement |
|---:|---:|---:|---:|---:|
| .10 | .65180 | .15921 | .15729 | .56786 |
| .15 | .70352 | .22860 | .08581 | .58304 |
| .20 | .75833 | .25046 | .06708 | .57054 |
| .25 | .84547 | .26041 | .05777 | .55536 |
| .435 | .91534 | .27050 | .04343 | .54911 |
| .95 | .83715 | .11220 | .00972 | .55536 |

At middle .20 every output record has positive signed half-phase margin across both measured and random seeds. The measured initial group labels agree with final labels only modestly above a chance-like level after allowing global inversion. Random group controls behave similarly. The narrow stable dyad regime does not directly reproduce the measured high-mode state in these whole-network probes. This is a finite grid and one nominal integrator setting, not proof that no network attractor with the signature exists.

All 240 ranks independently reconstructed, 480 raw simulated traces retained locally with hashes, 80 initial states and labels retained in Git. IPD-107 examines why the exact symmetric dyad orbit cannot be lifted to these graph structures.
