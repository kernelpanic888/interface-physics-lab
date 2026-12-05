# IPD-144 — Joint state support across simulated indices
Protocol ed0956f. 1,818 candidate rows (individual and repeat-mean) and 108 tolerance summaries. At the repeat-mean level:

|Network|Model|Nearest core-only index|Core distance|Half margin there|Measured index20 half margin|
|---|---|---:|---:|---:|---:|
|R1|Nominal|7|.0834|+.0275|−.0419|
|R1|Fixed .75|9|.0729|+.0491|−.0419|
|R1|Smooth .50|12|.0132|−.0503|−.0419|
|R11|Nominal|9|.0219|+.1554|−.0589|
|R11|Fixed .75|12|.0260|+.1191|−.0589|
|R11|Smooth .50|12|.0213|−.0610|−.0589|

A joint state **is present** in the smooth-law ramp at index12 for both networks: global core order and leaf core cosine close to measured middle, signed graph margin close with correct sign. This is a retrospective different-index match, not the originally calibrated index20 result. At individual repeat level R1 repeat1 actually has a positive observed graph margin despite negative mean, so 'negative required' is a hypothesis criterion not universal repeat fact. All tolerance grids retained. No claim about unvisited attractors or real coupling law.

Next: take the core-only selected simulated index12 unchanged, calculate D on these previously unscored paired ramp records, compare actual middle D and half-band graph margin/leaf phase. Then test whether a single revised smooth-law gain (0.50×12/20=.30, derived from core match) transfers without choosing by D/half phase to the full remaining network set, preserving this retrospective two-network selection caveat.
