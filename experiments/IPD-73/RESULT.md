# IPD-73 — Half-band removal reduces the simulated dip without eliminating it

Mean D across ten configurations; the last column counts D at K=.10 below both .05 and 1.

| RK4 substeps | Input | .05 | .10 | .50 | 1 | Dip cases |
|---:|---|---:|---:|---:|---:|---:|
| 4 | Raw | .86534 | .64451 | .93112 | .85003 | 10/10 |
| 4 | Core | .79929 | .83340 | .84913 | .77255 | 1/10 |
| 4 | Core + half | .65493 | .63797 | .86771 | .78026 | 6/10 |
| 4 | Full minus half | .88984 | .75907 | .93889 | .85040 | 10/10 |
| 8 | Raw | .87015 | .65826 | .95765 | .85778 | 10/10 |
| 8 | Core | .76022 | .85597 | .86969 | .77439 | 0/10 |
| 8 | Core + half | .66211 | .67302 | .86588 | .79897 | 4/10 |
| 8 | Full minus half | .87629 | .75906 | .96386 | .85668 | 9/10 |

The half band reduces mean middle D substantially when added to core, at both step sizes. It also impairs weak K=.05 in the model, making the core-plus-half mean dip inconsistent across numerical resolutions. Removing it from full voltage improves middle D but retains a dip in most configurations. The core-only model nearly eliminates the dip. Thus frequencies outside the narrow core and half bands also contribute in the nominal simulation. The simulated raw dip is robust to halving the timestep in this grid, without establishing full numerical convergence or hardware correspondence.

Replayed 40 raw references, independently reconstructed all 320 rank vectors and D values, verified reconstruction of edited signals. Finer-step raw simulated arrays retained locally with hashes. Next compare the same spatial-residual and matched-energy half/complement intervention used in IPD-66 on the nominal simulation, so spectral sensitivity is compared under like operations.
