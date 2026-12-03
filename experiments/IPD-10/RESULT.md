# IPD-10 — first diagnostic stage

## Plain result / Коротко

Провал распознавания связей выдержал независимый численный пересчёт и выбранные изменения временных настроек. Простая виртуальная сеть его не воспроизвела. Причина настоящего эффекта не установлена.

The recognition valley survived independent numerical recomputation and the selected temporal controls. The simple virtual network did not reproduce it. The physical cause remains unknown.

## Frozen design and coverage

Protocol commit 4876a87 preceded all new diagnostic outputs; implementation 3b6207e. Already inspected R11–R14 only: this is exploratory diagnosis, not new blind replication. Train repetition1/test3. Numeric audit: 16 network-index conditions, 7 SVD ridges, 6 positive-ridge Gram comparisons each =96 complete full/reduced comparisons. Real controls: 4 networks ×9indices ×6settings ×2ridges =432 conditions. Toy:20seeds ×11couplings ×6settings =1320 conditions. Every run completed. 33 tests passed; five subtests also passed.

## Numerical audit

SVD solves each full/reduced regression and evaluates actual held-out residuals. Existing Gram implementation uses normal equations and expanded residual second moments. Every symmetric score ranking and local edge D agrees across all96 comparisons; maximum mean-D discrepancy0. One preregistered MSE flag remains: R11/index95/ridge1e-6, maximum MSE difference1.3353906425095374e-8, score difference2.7010119682535638e-8, rank discrepancy0. This small normal-equation versus SVD discrepancy in a difficult regime does not alter the valley diagnostic. We did not change thresholds or erase the flag. Zero-ridge SVD outputs are retained; they are not counted as independent Gram comparisons.

## Real temporal controls

At ridge .01, both band contrasts stayed positive for all4networks in all6settings (24/24 network-setting valleys). At ridge1e-6,3/4networks showed a valley in each setting (18/24); failing network R11 in five settings, R14 for history_gap5. Thus the identity of the failing network is itself setting-sensitive. All 48 contrasts retained in real-contrasts.csv.

All settings use exactly5000 training targets and the same29980 held-out targets. Original lag2 is replaced by two features at [h,h+g], with h1or5, g1/5/15, and training target stride1/3/5. These are row selections on the original sampling grid, not resampling the physical dynamics. At30kHz baseline offsets are33.3/66.7µs; gap15 offsets33.3/533.3µs; horizon5 offsets166.7/200µs. Lowpass1500Hz source metadata does not make neighboring samples independent. Stride controls change time coverage despite fixed sample count; nonstationarity is not eliminated. This stage does not reproduce original full-29998-training-row D exactly by design.

## Toy controls and negative outcome

Stable five-node diffusion path with independent process noise, separate training/test trajectories, fixed seeds and common random numbers across settings. No valley under the predeclared band rule:0/20 seeds for each of6settings (0/120 seed-setting cases; settings are dependent within seed). No tuning or search for a visually matching model was performed. Most conditions reach D=1, limiting this toy's discriminatory power. The horizon5 setting loses some strong-coupling accuracy, without producing weak>middle and strong>middle together. This does not exclude nonlinear dynamics, filtering, other graph families or measurement effects in the real apparatus. Model coupling is not physically calibrated to dataset kappa. At k=0 the reference topology represents potential links, not active interactions; values there are diagnostic only and excluded from bands.

## Explanation ledger

| Explanation | Outcome within this stage |
|---|---|
| Valley entirely created by tested normal-equation arithmetic | Weakened: all96 ranks/D agree with direct-residual SVD. One small MSE flag retained. |
| Valley disappears if the tested temporal settings change | Weakened at ridge.01:24/24 network-setting valleys survive. Other grids remain open. |
| Regularization/method choice affects result | Supported as sensitivity, not physical mechanism: ridge1e-6 fails6/24 here; prior IPD09 controls remain mixed. |
| This stable linear five-node model is sufficient to recreate valley | Not supported:0/120 seed-setting valleys. Restricted negative result, substantial ceiling effect. |
| Synchronization/nonlinearity/filtering causes actual valley | Open: no intervention establishing a physical mechanism. |
| Channel labels map directly to graph nodes | Open: inspected source describes columns/DAQ ports without explicit ordering table. |

## Provenance and reproducibility

See results/IPD-10-20261203/{audit,real,toy}/provenance.json, metrics, contrasts, summary.json, all NPZ scores/MSEs/ranks and per-seed raw toy archives. Raw data archives from prior stages unchanged. Run with BLAS threads1:

```
python -m src.explanation --mode audit --out NEW_EMPTY_PATH
python -m src.explanation --mode real --out ANOTHER_EMPTY_PATH
python -m src.explanation --mode toy --out THIRD_EMPTY_PATH
python -m scripts.summarize_ipd10
```

Summary script targets the fixed results directory and must only be run once there (CSV append); regenerate elsewhere or remove only independently reproduced summary files in a new copy. Pipeline refuses preexisting run directories. Existing DOI10.5281/zenodo.24764728 archives v0.12.0, which precedes IPD-10; new results are in Git and are not represented as included in that DOI.

## Execution notes and remaining boundary

Initial test invocation failed because pytest was absent; installed it in project venv. First new test incorrectly expected an uncentred linear trend difference after per-column centering; corrected the test to check independently computed nonlinear-feature offsets. Research runs started only after33 tests passed. Original scientific estimators and historical results were not overwritten. Source API attempts and their returned responses retained separately; unavailable correspondence is not inferred by graph fitting. No new physical network or independent apparatus tested. No universal law or causal mechanism claimed.
