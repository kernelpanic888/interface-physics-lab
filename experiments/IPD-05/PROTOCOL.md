# IPD-05 v0.1 — Local Interface Geometry
Frozen before R5/R6 scoring. No empirical results.
Dataset: https://doi.org/10.5281/zenodo.3521009.
Reuse the IPD-03 prediction_scores unchanged. Networks R5 and R6, indices 0,5,10,20,50,100; repeats 1 and 3 for fitting and held-out evaluation. All previous experiments remain unchanged.
## Local distinguishability
For each physical edge (i,j), compare its predictive score against every unique distance-two nonedge sharing either endpoint, using shortest-path graph distances from the physical adjacency. D_ij is the fraction of these comparisons won, counting ties as half. Values 0–1; 0.5 is the no-ranking-skill reference under exchangeability, not an independent statistical test. This is a label-dependent evaluation diagnostic, not an operational detector. Exclude an edge with no eligible negatives from every condition and report coverage. Calculate for correlation, pairwise and conditional methods. Do not select candidates using measured scores.
## Primary criterion
For the conditional method, compute mean D over the same eligible physical edges at each index, and mean pairwise phase-locking value (PLV) over those edges. On each network require (1) mean D at 5,10 > D at 0; (2) mean D at 5,10 > mean D at 50,100; (3) mean PLV at 50,100 > mean PLV at 5,10. Both networks must pass all three. No threshold tuning, no p-values. Relative contrast, not proof of high absolute accuracy.
## Secondary
Compare all methods; report per-edge D and PLV, graph distances, global AUC/AP, descriptive per-distance score and PLV summaries. Within each condition compute Spearman between true-edge D and PLV (undefined if constant); do not infer causation. All distance-one pairs are physical edges by definition, so distance is not a predictor or an independently adjusted confounder; distance-two negatives define the comparison set.
PLV = absolute time mean of exp(i*(phase_i-phase_j)); demean voltage and use Hilbert phase, trim 500 samples at each end. This is distinct from global phase coherence in IPD-04. Scalar voltage is only a phase proxy. Same apparatus, assumed node-column identity, dependent edges, sparse coupling grid, no causal or onset claim. Index zero is operational minimum.
Archive MD5 verified against Zenodo on execution; preserve per-source hashes and package versions. Preserve negative results.
