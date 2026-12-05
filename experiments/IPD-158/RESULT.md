# IPD-158 — Pooled zero candidate is stable but not unique
Protocol 256563ea; all 2,400 rankings over 32 target averages, 75 candidates each. The pooled zero-repeat1 and repeat3 both select typical diode/RC58/zrate .9. Nine of ten leave-one-layout-out training targets select it; one selects typical RC60/.9. The 20 per-layout/repeat winners span five combinations.

Pooled repeat separation .008026; mean network repeat separation .009168. Both descriptive tolerances (best distance plus separation) retain exactly three candidates:
- typical, RC58, zrate .9: distance .010995;
- typical, RC60, zrate .9: distance .015541;
- low_v diode, RC56, zrate 1.0: distance .017037.

Thus the strongest pooled candidate is stable, but the data do not uniquely identify a 10% nonlinear relaxation change; a different diode/RC combination at nominal relaxation has similar zero-lag fit. Frequency/RMS/CV mismatches remain. These are defined descriptive tolerances, not confidence regions or measured component uncertainty. No hardware identification.

Next: pre-register the two near-equivalent alternatives and test the same ascending coupling counterfactual at middle on R12–R20, preserving all emitted records. If another reproduces the coupled signature and parity equally, relaxation rate alone is not uniquely required even in this model family; if not, the coupled predictions discriminate these particular alternatives without establishing actual component values.
