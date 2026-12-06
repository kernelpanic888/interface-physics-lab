# FIP-05 — Signed loop area compared with published measurements

Status: reanalysis of reported numbers and vector-figure markers, not raw measurements. Independent physical literature experiment, not a new experiment by us.

## 1. Source and provenance

M. Pechal et al., Geometric Phase and Nonadiabatic Effects in an Electronic Harmonic Oscillator, Phys. Rev. Lett. 108, 170401 (2012), https://doi.org/10.1103/PhysRevLett.108.170401 .
Versioned preprint: https://arxiv.org/abs/1109.1157v2 and https://arxiv.org/pdf/1109.1157v2 . Both PDF and original TeX/EPS source archive downloaded and kept unchanged under sources/pechal2012. SHA-256:
- PDF e1f5ed1ef32d01b6fcde4c03cb827f379fbccc53c7c9f3461e4f493880bc2372
- source archive c4bc1388100a3fe425ba08f95132067143640cdc5bc9e6c33883b59703d97047

The archive contains four EPS figures and a TeX manuscript, not raw event records. A scoped web search using title, authors, dataset and ETH did not locate raw data. This does not prove that no dataset exists. The paper uses ac Stark shift calibration of drives and model-based conditional quadrature trajectories. Fig.3(c) x is inferred area between two conditional trajectories, not an independent direct area measurement. Preserve that limitation.

## 2. Test A — train on clockwise orientation; hold out counterclockwise

FIP-04 predicts that a signed alternating loop response reverses sign when orientation reverses. Competing models: zero phase (closed endpoint only); unsigned phase of the same function of area magnitude (orientation ignored); signed phase. Read all 20 measured markers from Fig.3(c) (PDF page 3: green circles counterclockwise, orange squares clockwise, T=300 ns; same detuning). Do not use fitted solid or theoretical dashed curves.

Extractor reads vector tick locations and Mathematica marker glyph origins, converts to plot units, estimates the small center offset from a rendered page, and independently checks against manually transcribed raster centers. A separate 81-combination sensitivity analysis varies glyph center offsets by ±0.5 PDF point for both orientations and coordinates. This is extraction sensitivity, not a confidence interval. Fit slope k through zero only to clockwise markers. Freeze k and predict the counterclockwise markers with sign reversed, unchanged or zero.

| Model | CCW held-out RMSE (rad) |
|---|---:|
| Signed area, trained on CW | 0.189 |
| Endpoint-only zero | 1.293 |
| Unsigned area, trained on CW | 2.718 |

All 81 center-offset alternatives favor signed area over both competitors. Independent approximate raster reading yields signed RMSE 0.191 rad and slopes +2.671 and -2.390; vector slopes +2.675 and -2.410.

**Negative result retained:** The orientation-specific through-zero slopes are not exact opposites. Their absolute magnitudes both exceed the ideal value 2 written in the paper; the extraction sensitivity ranges are [2.574,2.776] and [2.312,2.509]. Even free-intercept slopes differ (2.813 vs -2.487). The exact numerical coefficient and exact reversal symmetry are not validated by this figure. Raw measurement uncertainties, area calibration uncertainty and cross-run covariance are unavailable here; no physical significance judgment from glyph precision. Nonadiabatic effects or calibration are possibilities, not investigated explanations.

## 3. Test B — circle calibration and additional shapes

The authors publish the following ratios for geometric phase extrapolated to long drive duration relative to a circular path. From the candidate signed-area structure and their ideal shape geometry, predict the ratios without re-fitting:
- semicircle: 1/2; published 0.493 ± 0.016, residual -0.007
- inscribed square: 2/π; published 0.647 ± 0.016, residual +0.01038
- two equal oppositely oriented lobes: 0; published 0.00 ± 0.07, residual 0

All three lie within one quoted uncertainty of the ideal geometric prediction. Do not interpret quoted uncertainties as independent Gaussian standard deviations without source covariance. This is a re-check of derived published shape ratios, not blinded discovery or independent raw-data reanalysis. A pure endpoint model calibrated to assign the circle's nonzero phase to every closed path instead predicts ratio 1 for all three. An unsigned orientation model cannot account for the counterclockwise sign in Test A or the cancellation of nonzero opposing lobes.

## 4. Test limits and next discriminator

The physical result supports a composition-sensitive readout not determined by final oscillator displacement alone, in a specific calibrated quantum setting. It agrees with established geometric phase physics; no new law discovered. We have not shown that the readout is universally central, that all physical evolution preserves its form, or that a universal interface determines the dynamics. The actual phase in this setup is a difference between two conditional trajectories and includes a subtracted dynamical contribution. This is not a direct experimental realization of the exact finite central-extension oracle in FIP-04.

Next: identify a real independently probed evolution with enough calibrated input/output data to test symmetry preservation without fitting a symmetry-constrained model. Initial candidate: Zenodo 15925201, metadata saved under sources/photonic15925201. It describes photonic processor process tomography and contains plots and a Python data file, but suitability for independently reconstructed unconstrained transfer maps is not yet established. Inspect as data only. Avoid confusing probed qubit transition geometry with canonical classical phase-space geometry. If inadequate, retain negative source-screening result and continue searching.

## 5. Reproduction

Run using Python 3.11 with PyMuPDF (version in receipt):
```sh
work-pechal-venv/bin/python pechal_phase_audit.py > rerun.json
cmp rerun.json pechal_phase_audit.json
```
Two runs byte-identical. Archived 240 dpi page is a derived raster for verification only; markers and ticks traceable to the source PDF. Report, code and JSON retained.
