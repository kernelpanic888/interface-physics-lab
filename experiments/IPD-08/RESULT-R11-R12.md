# IPD-08 — R11/R12 archive audit and restored result

Verified 2026-12-03. The previous result commit is absent from upstream main at ee104d5; this document restores it additively. Original archive: evidence/IPD-08/IPD-08-20261202T232349Z-16604.zip (unchanged bytes). See verification.json for SHA256.

## Results
Canonical conditional VAR: 4/4 prespecified contrasts PASS. Conditional family: 16/16 PASS. All methods: 20/24, method-general criterion FAIL. Pairwise VAR and Pearson both fail weak>middle on both networks. These negative results must not be hidden by conditional-family success.

| Network | Mean weak D | Mean middle D | Mean strong D | Weak−middle | Strong−middle |
|---|---:|---:|---:|---:|---:|
| R11 | 0.7141374165 | 0.4965208489 | 0.6593540019 | 0.2176165675 | 0.1628331530 |
| R12 | 0.7813086636 | 0.4843058148 | 0.6321476261 | 0.2970028488 | 0.1478418113 |

Canonical descriptive sampled minima on indices10–40: R11 index19 D=0.4081442387; R12 index23 D=0.3921544607. These are sampled minima, not continuous extrema or physical thresholds.

## Verification
ZIP CRC passes; experiment_exit=0 and tee_exit=0 in original bundle. Recomputed all 1212 local-D means from 458136 archived pair scores and decoded topology; regenerated all 24 contrasts and compared against run.json. Complete grid 2 networks ×101 indices×6 methods. 404 recording hashes supplied by historical run; fresh archive reanalysis is not a complete fresh predictor replay. New fixed-grid IPD-09 includes direct replay at 10 indices per network. Original run code ee104d5 is in Git history. Test logs retained (28 original tests in archive, 30 tests in current checkout).

## Reader recovery
Only in-search-of-interface-physics-v0.10.html located in Downloads and searched Codex folders. No original v0.11 HTML recovered from referenced chat or local search. Therefore original v0.11 cannot be verified byte-for-byte; an explicitly reconstructed cumulative v0.11 is generated from preserved v0.10 plus verified IPD-08 results. It must not be described as the recovered original. New cumulative v0.12 adds IPD-09.

## Claim boundary
Source describes simultaneous structure and 28 node-voltage columns. Explicit column-number to graph-node-ID table not found in inspected source. Identity ordering remains an assumption. No causal mechanism, universal law, calibrated physical coefficient or independent apparatus replication established. The prior broad wording “confirmed regularity” is restricted here to the four operational model-specific contrasts.

Additional verification: all archived global ROC AUC, AP, prevalence and fractional precision@42 values recomputed from pair scores, and all 50904 local-edge D rows compared to reconstructed matrices (see machine report for exact count). Raw-signal phase coherence and PLV have not been independently replayed across the full 101-index grid.
