# IPD-170 — Real-hardware discriminator (not executed)

## Question
Does the physical middle-regime recognition loss arise from history-conditioned organization of antipodal subharmonic phases, and is altered intrinsic nonlinear relaxation required to reproduce the observed cycle response? This protocol distinguishes the two model effects in IPD149/157 from actual hardware causation.

## Evidence required before execution
- Explicit physical oscillator index ↔ acquisition-channel/column ↔ adjacency row/column map, with the original R1–R20 structure readback. For hybrid ER/SW, the actual stored LabVIEW Laplacian and output/input channel wiring, not a graph inferred from the target signals.
- Per-node R10, C3 (and R3+R5, C1/C2, R1/R6/R11/R12/R14), diode identification or measured activation curve, power supply and calibrated effective voltage gain of each coupler at recorded control index. Acquisition transfer function, actual per-channel sample rate and delay, plus timing order/dwell between settings.
- Simultaneous v1/v2/v3, measured coupling input/output on representative leaf/hub pairs and no-leaf neighbors, with voltage units and timestamp provenance. More scalar v2 files alone cannot certify the latent nonlinear relaxation or actual gain.
- Actual intervention capability and permission from apparatus owner; no experiments with hardware have been run by this project.

## Frozen physical comparisons
1. **Path control:** same physical graph and final calibrated coupling, randomly assigned ascending, descending, and direct-set schedules with matched dwell and acquisition length. Repeat each using independently reset initial states (record actual reset), then replay the path without resetting. Use identical sampling and acquisition filtering. Verify actual coupling rather than assuming nominal index/100.
2. **Intrinsic relaxation control:** on a bench with independently measured R10/C3, compare baseline and a known moderate change of the v3 relaxation time constant with the same nominal circuit components/graph/coupling. The model rate .9 corresponds to a time constant 1/.9 times baseline if all other terms unchanged. Calibrate actual changed frequency and isolated waveform from zero coupling first, without selecting by middle D. Restore original hardware and run recovery controls.
3. **Frequency control:** if feasible, independent global clock/time-scale change while holding relative nonlinear relaxation unchanged, matched waveform duration in cycles. This discriminates the rate effect from sampling/timing alone.
4. **Topology control:** include same R1-like graph and an explicitly read-back no-leaf graph to test graph association without assuming leaf-specific cause. Randomize order of independent trials; preserve all raw measurements, failures, metadata and actual control voltages.

## Analysis and predeclared direction
- Compute existing IPD rank D with frozen two-lag .01 estimator and separate period-normalized sensitivity, no optimizing mapping or interval by scores. Known physical edges used only for scoring.
- Whole-record core/half phasor first/second moments, signed graph margin and graph-mode shares; use scaled frequency bands from measured dominant peak as in IPD160/165. Record all settings, both endpoint and matched core-order views; predeclare exact gain anchor selection before reading new outcomes.
- Cycle-domain formal H and direct independent peak-parity gain from IPD132, all lag/ridge settings, opposite independent repeats.
- Primary path prediction (IPD157): at identical final gain, ascent has more negative middle signed graph margin than matched direct-setting, with lower D on average; occupancy of two-phase regime itself need not differ. Stronger model prediction is directional matched contrasts over graphs, not exact D equality.
- Primary intrinsic prediction: independently increasing v3 relaxation time attenuates excessive negative alternating gain magnitude while preserving relevant middle phase structure; use measured v3 and coupling current to assess the actual response rather than treating observational regression H as causal transfer.
- Direct observations of physical coupling and latent state must agree with the proposed model; a reproduced D dip alone is insufficient. Report opposite/no effects and alternative mechanisms. Include measurement uncertainty and replicate dependence; do not treat correlated edges or repeated configurations of one apparatus as independent physics platforms.

## Decision boundary
A successful controlled real-hardware path test establishes a path effect for that apparatus. A successful independent relaxation intervention with measured state/coupler variables supports a physical component mechanism for that apparatus; failure or conflicting effects reject/limit it. Neither one identifies a universal law. No current public record contains all these controls.

Status: **NOT RUN — external hardware/measurement evidence required.** This is a plan for an apparatus owner, not a fabricated experimental result. Preserve it separately from verified numerical and archival results.
