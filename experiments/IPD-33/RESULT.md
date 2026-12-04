# IPD-33 — Two distinct failure modes of the stability gate

R17 at index 20: every nonzero gain improved repeat-3 D (+.050 to +.087) and reduced repeat-1 validation MSE, yet the stability gate rejected all seven. Gain .25, for example, changed stability from .35247 to .34924 and D from .49970 to .54934.

R20 at index 95: gain 1 improved forecast MSE (.00662 to .00424) and stability (.599 to .744), yet D fell from .70947 to .68646. Gain .25 improved D to .71927 but failed the stability gate. Several gains that passed the gate (e.g. .5, with D .70116) would have met the endpoint tolerance. Thus strict stability protection can reject real gains, and improving stability and prediction error together can still lose edge accuracy.

This retrospective grid uses repeat-3 topology for diagnosis. It cannot certify any alternative selection rule on these same configurations. The frozen verdict remains 4/6 across R15–R20. The full grid replays all previously scored conditions to 1e-12; 144 D values were independently recomputed from 42 edge ranks each. Inputs, matrices, errors and rankings are preserved. Mapping remains assumed and physical cause open.
