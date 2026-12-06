# A bounded channel model improves held-out word predictions

Fit one rotation and one isotropic contraction per gate and two readout endpoint probabilities at each delay using exactly the FIP-36 calibration words. A contraction in [0,1] times a rotation is a unitary channel composed with a qubit depolarizing channel; the readout interpolates between two valid probabilities. Composition therefore gives valid probabilities for every word. The initial +Z state, isotropic contraction and Z-axis readout restrict this family: this is not a test of physicality alone. The optimizer starts near nominal gates and chooses the lower calibration loss among successful starts. No identification of unique physical axes follows.

At all 39 delays at least one fit converged. The bounded model reduced RMSE on the same 42 non-calibration measured words at every delay. Pooled probability RMSE was 0.01634, versus 0.08367 for the unchanged unconstrained reconstruction. Both models receive data from the delay being evaluated; the held-out unit here is a word, not a delay or apparatus. Recalculated linear predictions agree with FIP-42. The four FIP-41 target words are absent from this archive.

| Absolute FIP-41 forecast | Before final X | After final X |
|---|---:|---:|
| Delay 500 | 2.05 pp | 48.60 pp |
| Other 38 delays, median | 3.55 pp | 47.62 pp |
| Other delays, range | 0.94–6.86 pp | 45.60–48.86 pp |

The ordering held at 38/38 other delays. Both FIP-41 thresholds held at 34/38 (linear: 27/38). FIP-41's frozen numerical forecast remains available for prospective testing. These more stable predictions still depend on model assumptions. The high-contrast forecast in particular could reflect the nearly ideal quarter-turn geometry of the chosen starting family. Compare against nominal rotations with no gate calibration, then allow anisotropic noise under held-out scoring to determine what the calibration actually adds.

Source and reconstruction: the same SHA-256 verified no_Iz data from Zenodo 5146074, bounded_channel.py /path/to/2103.03008.zip then plot_bounded_channel.py. The receipt includes per-word predictions, observations, fit statuses, losses and parameters.
