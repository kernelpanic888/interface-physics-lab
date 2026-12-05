# IPD-157 — Distinct relaxation and history effects in controlled simulation
All 36 trajectories finished, 756 voltage records +36 state tables size/hash verified; 252 cycle records nonempty, 810 fits. Nine layouts, same seeds, duration, .06 final gain. The old-clock arm keeps exact IPD-147 clocks and changes only nonlinear relaxation rate from1 to.9 (same typical diode/RC58 and ascent). The constant arm keeps IPD-155 .9 model and clocks, changing only gain path to fixed .06.

|Metric middle|Original rate1 ascending|Rate .9, original clocks ascending|Rate .9, independently normalized clocks ascending|Rate .9 constant|
|---|---:|---:|---:|---:|
|Mean D|.51280|.47315|.47377|.53122|
|Mean signed half margin|−.18102|−.24250|−.21537|−.05843|
|Mean leaf half cosine|−.97470|−.39442|−.41233|−.40530|
|Median formal H|−.94438|−.20449|−.24094|−.21429|
|Median independent direct gain|−.94411|−.20105|−.23380|−.21039|

Measured D .47961, margin −.16814, leaf cosine −.30676, H −.14164, direct −.13483. With exact old clocks, reducing rate alone changes formal and direct gains toward observation, and every middle graph margin is negative; no clock correction is required for that improvement. At rate .9 and its normalized clocks, ascent gives a more negative graph margin than fixed gain in 9/9 paired layouts, lower D in7/9. Constant-gain first vs last D .51007/.53122, margins +.00932/−.05843. Thus the longer history alone does not reproduce the ascending phase structure; changing rate primarily attenuates local alternation, whereas path changes the spatial organization. All 15 settings retain negative numerator/H/direct signs in all18 folds each new arm; the values are still not equal to measured.

This is a model-intervention result, not an identification of actual circuit component .9. IPD-158 found near-equivalent zero-only candidates, including an unaltered relaxation rate, now tested in IPD-159. Actual hardware causation remains open.
