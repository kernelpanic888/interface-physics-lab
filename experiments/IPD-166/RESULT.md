# IPD-166 — External high-mode intervention: strong degradation transfers, SW middle rescue fails
264 directional fits; original and identity D exactly replayed; max relative half-band energy error 2.0e-15 and out-of-band complex error 4.21e-16. Each graph edit changes the top7 Laplacian share at fixed total half-band energy, using the frozen matched states.

|Pair / recipient|Graph share before→after|ΔD one step / period scaled|Feasible matched random controls|
|---|---|---|---|
|ER1 middle|.6612→.0159|+.0167 / +.0676|0/8|
|ER15 strong (donor1)|.0159→.6612|−.0687 / −.0868|5/8; mean −.0345/−.0429|
|ER2 middle|.5922→.0159|+.0901 / +.0743|0/8|
|ER15 strong (donor2)|.0159→.5922|−.0667 / −.0814|7/8; mean −.0206/−.0293|
|SW3 middle|.3917→.0158|−.0443 / −.0443|1/8; mean −.0295|
|SW19 strong|.0158→.3917|−.1169 / −.1169|8/8; mean −.0511|

All three strong recipients become less distinguishable when high graph-mode energy is increased, more than mean feasible matched controls. ER middle rescue direction transfers but random matched controls infeasible for such a large decrease, limiting specificity. SW (no leaves) middle edit actually degrades D even though signed phase margin improves from −.1722 to −.0011. Therefore removing high-mode energy is not generally sufficient to reverse D loss; graph association and estimator performance are not interchangeable. All clipped controls and failures retained. Digital signal intervention only, not physical state perturbation. Channel-order assumption remains.

Next: combine with IPD-165 topology-free antipodal state evidence. Investigate physical model numerical/seed robustness before final causal boundary; actual source component and perturbation evidence still required.
