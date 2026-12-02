# IPD-09 — Conditioning and estimator dependence

Completed 2026-12-03. Preregistration commit 6a8c006 was pushed before any R13/R14 download, extraction or scoring. Estimator code fixed at20cde14; Stage B used commit7ecc0f3 with identical predictor code. No tuning after new-network results. All runs completed without execution blocker. Source mapping verification remains incomplete (see CHANNEL-MAPPING.md).

## Exploratory R11/R12

Canonical primary 4/4; ridge family 27/28; every method combined 39/48. Overall robustness FAIL.

| Network | Method | Weak−middle | Strong−middle | Both pass |
|---|---|---:|---:|---|
|R11|correlation|-0.021551677|0.045099320|False|
|R11|pairwise|-0.071999870|0.068993094|False|
|R11|partial_ledoit_wolf|0.007441011|0.035972910|True|
|R11|plv|0.233138297|0.073760684|True|
|R11|ridge_0|0.068944076|0.026573735|True|
|R11|ridge_0.0001|0.073403348|0.045355815|True|
|R11|ridge_0.001|0.043071788|0.077112520|True|
|R11|ridge_0.01|0.197180152|0.132121774|True|
|R11|ridge_0.1|0.379571903|0.203337658|True|
|R11|ridge_1|0.399043336|0.205164414|True|
|R11|ridge_1e-06|0.069895131|-0.004479593|False|
|R11|spearman|-0.021182430|0.048254046|False|
|R12|correlation|-0.042652148|0.048106460|False|
|R12|pairwise|-0.057129867|0.065400807|False|
|R12|partial_ledoit_wolf|-0.010722790|-0.007906609|False|
|R12|plv|0.233121899|0.120990246|True|
|R12|ridge_0|0.283179161|0.127333879|True|
|R12|ridge_0.0001|0.183267033|0.140234871|True|
|R12|ridge_0.001|0.092741680|0.226633833|True|
|R12|ridge_0.01|0.303360708|0.157493018|True|
|R12|ridge_0.1|0.347953480|0.117379855|True|
|R12|ridge_1|0.334013825|0.140994709|True|
|R12|ridge_1e-06|0.272203281|0.118193014|True|
|R12|spearman|-0.043220095|0.045951817|False|

Canonical band means (sparse fixed grid, not IPD-08 dense bands):

| Network | Weak | Middle | Strong |
|---|---:|---:|---:|
|R11|0.725093047|0.527912894|0.660034668|
|R12|0.794384211|0.491023503|0.648516521|

Conditioning association: descriptive Spearman across ten conditions per network, no significance test or causal interpretation.

| Network | Ridge | rho log10(condition) vs D |
|---|---:|---:|
|R11|0|-0.042424|
|R11|1e-06|-0.236364|
|R11|0.0001|0.042424|
|R11|0.001|0.248485|
|R11|0.01|0.090909|
|R11|0.1|-0.054545|
|R11|1|-0.066667|
|R12|0|-0.212121|
|R12|1e-06|-0.212121|
|R12|0.0001|0.006061|
|R12|0.001|0.381818|
|R12|0.01|-0.212121|
|R12|0.1|-0.224242|
|R12|1|-0.284848|

Unregularized Gram condition range 2786.26–2.34146e+08. Max direct/SVD prediction discrepancy 1.30895e-12; Gram versus residual MSE 1.28624e-14.

Label sensitivity R11, index20: observed D 0.502914; 100 fixed-seed permutation range 0.395250–0.628579, mean 0.509548. Descriptive only; cannot verify channel mapping.

Label sensitivity R12, index20: observed D 0.535694; 100 fixed-seed permutation range 0.399742–0.609265, mean 0.499477. Descriptive only; cannot verify channel mapping.

## Preregistered R13/R14

Canonical primary 4/4; ridge family 27/28; every method combined 39/48. Overall robustness FAIL.

| Network | Method | Weak−middle | Strong−middle | Both pass |
|---|---|---:|---:|---|
|R13|correlation|0.019171529|0.013006563|True|
|R13|pairwise|-0.052346001|0.037027756|False|
|R13|partial_ledoit_wolf|-0.014559468|-0.018552444|False|
|R13|plv|0.299104875|0.083440358|True|
|R13|ridge_0|0.085508454|0.017366972|True|
|R13|ridge_0.0001|0.042642287|0.046732262|True|
|R13|ridge_0.001|0.027839976|0.131060115|True|
|R13|ridge_0.01|0.120617631|0.104149918|True|
|R13|ridge_0.1|0.274431130|0.124483132|True|
|R13|ridge_1|0.364912484|0.064389722|True|
|R13|ridge_1e-06|0.081300996|-0.006250491|False|
|R13|spearman|0.019980339|0.020990233|True|
|R14|correlation|-0.041772720|0.033694781|False|
|R14|pairwise|-0.195359460|-0.038136559|False|
|R14|partial_ledoit_wolf|-0.092923942|0.079920655|False|
|R14|plv|0.277734358|0.192862475|True|
|R14|ridge_0|0.157781137|0.011174655|True|
|R14|ridge_0.0001|0.137945152|0.106294425|True|
|R14|ridge_0.001|0.075490888|0.233440429|True|
|R14|ridge_0.01|0.222100544|0.164926297|True|
|R14|ridge_0.1|0.330613436|0.167638369|True|
|R14|ridge_1|0.372779658|0.153617420|True|
|R14|ridge_1e-06|0.157740842|0.017617925|True|
|R14|spearman|-0.045099054|0.040645856|False|

Canonical band means (sparse fixed grid, not IPD-08 dense bands):

| Network | Weak | Middle | Strong |
|---|---:|---:|---:|
|R13|0.649485220|0.528867589|0.633017507|
|R14|0.751208305|0.529107761|0.694034059|

Conditioning association: descriptive Spearman across ten conditions per network, no significance test or causal interpretation.

| Network | Ridge | rho log10(condition) vs D |
|---|---:|---:|
|R13|0|-0.260606|
|R13|1e-06|-0.260606|
|R13|0.0001|0.369697|
|R13|0.001|0.684848|
|R13|0.01|0.115152|
|R13|0.1|-0.369697|
|R13|1|-0.418182|
|R14|0|-0.187879|
|R14|1e-06|-0.127273|
|R14|0.0001|0.272727|
|R14|0.001|0.539394|
|R14|0.01|0.139394|
|R14|0.1|-0.224242|
|R14|1|-0.163636|

Unregularized Gram condition range 3227.13–1.97943e+08. Max direct/SVD prediction discrepancy 4.1892e-12; Gram versus residual MSE 1.54317e-14.

Label sensitivity R14, index20: observed D 0.531309; 100 fixed-seed permutation range 0.378632–0.623147, mean 0.495714. Descriptive only; cannot verify channel mapping.

Label sensitivity R13, index20: observed D 0.451751; 100 fixed-seed permutation range 0.375875–0.653886, mean 0.508158. Descriptive only; cannot verify channel mapping.

## Interpretation and negative results

The primary sparse-grid canonical pattern replicates on two new configurations of the SAME apparatus. Regularization changes ranking contrasts: ridge1e-6 fails strong>middle on R11 and independently R13, while ridge0 passes these chosen contrasts. Thus the dependence is not monotonic in ridge, and high condition numbers alone do not prove numerical failure or a physical mechanism. Full spectral/conditioning diagnostics and all failed methods are retained. The canonical scores exactly reproduce archived IPD-08 D at20 shared conditions; all40 input hashes match. This does not replay the full dense experiment.

Independent mathematical controls give mixed results; these are not independent laboratories, investigators or apparatus. PLV passes both contrasts on all four configurations, whereas Pearson/Spearman, pairwise VAR and precision partial correlation do not uniformly pass. A PLV success does not identify a causal interaction.

## Coverage and verification

80 raw recordings loaded (30000×28 each); 40 network×index conditions; 480 method-condition metric rows; 280 ridge diagnostic rows. Thirty unit tests pass, including SVD/augmented least squares, residual/Gram identities, zero-ridge equivalence and singular predictors. Two real-data index0 cases per stage cross-check all seven ridges against SVD. Runtime audits assert complete unique coverage and finite JSON, numerical tolerances1e-7 predictions/1e-9 MSE, and exact canonical D/hash replay in Stage A. No edge-IID inference.

## Preserved provenance and limitations

Original IPD-08 received ZIP and Structure.zip are committed unchanged. Original R11/R12 archives retained in Downloads; newly downloaded R13/R14 retained in data/raw and available publicly at original Zenodo URLs. Oversized original1GB archives are not duplicated in Git; live Zenodo MD5 and newly computed SHA256/bytes recorded in evidence/sources. All used raw recordings SHA256, exact code commits, frozen environment, run logs, permutation controls, diagnostics, negative results retained. No rewritten Git history.

Original reader v0.11 not located: preserved v0.10, explicitly reconstructed v0.11, new cumulative v0.12. Main source text inspected; explicit column↔node table absent in inspected text; inaccessible supplementary ZIP/figure requests hit recaptcha. No claim to exhaustive source or wiring verification. No physical cause, universal law, calibrated coupling coefficient, external apparatus replication or prediction of interaction onset established.

## Next protocol candidate (NOT executed)

Before any R15+ access, preregister temporal downsampling/lag-in-physical-time and repeat1→2/3 sensitivity to separate sample redundancy from regularization effects. Resolve mapping through explicit published acquisition/wiring documentation if accessible, without optimizing labels to improve scores. This is a proposal, not a result or newly frozen experiment. R15+ not downloaded or scored.
