# IPD-112 — Prefix selection fails to recover the measured forced-leaf phase branch

Mean suffix sign agreement across 280 leaf records per anchor (raw simulated responses).

| Anchor | Selected seed | Random seed expectation | Any-seed oracle | Measured prefix persistence | Seed disagreement |
|---|---:|---:|---:|---:|---:|
| Weak | .44643 | .45357 | .68214 | .51429 | .45714 |
| Middle | .49643 | .51071 | .76429 | .72143 | .50714 |
| Strong | .58214 | .58214 | .58214 | .95000 | .00000 |

Separate segment filtering produces essentially the same outcomes. The middle measured phase sign persists more often than selected nominal responses; selecting the best prefix match does not reliably identify the suffix branch. An any-seed oracle is descriptive and uses the outcome. The model receives the recorded parent suffix, so this is conditional replay and not prospective. All 1,680 rows and input hashes retained.

Next examine actual within-record phase-state switches rather than only average correlations. Use leaf-parent half-phase relative phasors and fixed hysteresis thresholds to count transitions between aligned and opposing states, residence time, and local half-amplitude around switches. Compare the nominal forced responses and measured data. This tests whether the intermediate state involves amplitude-mediated phase fluctuations and whether the model captures them.
