# FIP-32 · Forecasting measured order contrasts

Six matched pairs of held-out gate words were available at all 39 archive delays. For each pair we subtracted the frequency of outcome zero for the second word from that for the first. The single-qubit gate model was fitted separately at each delay using FIP-07 calibration words. Across 234 comparisons the contrast RMSE was 0.06055 versus 0.38006 for the order-insensitive prediction of zero. The model improved RMSE at 39/39 delays. All 156 forecasts with absolute size at least 0.10 had the measured sign (zero ties). These are four pairs observed repeatedly. The two remaining pairs also appear in the figure and receipt.

Source: [Zenodo 5146074](https://doi.org/10.5281/zenodo.5146074), raw ZIP SHA-256 e3735bfc0d279f4bb9c477297610e686f098f64dc20c6c80b6c0b86d3414e794. Reproduce with adjacent_swaps.py and plot_adjacent_swaps.py using gst_structure_audit.json. Each panel compares the words in its title (first minus second); X, Y, I denote archive gates Gx, Gy, Gi.

This retrospective comparison tests held-out sequences in one apparatus. Delay-specific calibration supplies information from each delay; it does not forecast a future delay. Models of pulse dynamics could agree on these same contrasts. The two-qubit mixed-order forecasts in FIP-31 still require corresponding measured sequences.
