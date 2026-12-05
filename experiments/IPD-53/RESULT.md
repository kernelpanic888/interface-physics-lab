# IPD-53 — Middle-regime errors recur, with weaker agreement

Each row averages 30 fixed-training comparisons (10 configurations × 3 training repeats). Error and conditional recurrence are averaged over both evaluation directions. Excess is joint error minus the product of the two error rates within each fixed-training comparison.

| Model | Anchor | Error | Joint error | Excess | Margin correlation | Recurrence |
|---|---|---:|---:|---:|---:|---:|
| Raw | Weak | .21482 | .13728 | .09027 | .84833 | .64265 |
| Raw | Middle | .51681 | .31367 | .04627 | .27358 | .60892 |
| Raw | Strong | .33917 | .20533 | .09002 | .41158 | .60049 |
| Core | Weak | .26866 | .17750 | .10470 | .85532 | .66435 |
| Core | Middle | .44035 | .26039 | .06634 | .38220 | .59292 |
| Core | Strong | .38787 | .25550 | .10373 | .52100 | .65457 |

The raw model has positive excess recurrence in 26 of 30 middle comparisons, yet both average excess and margin correlation are lowest there. Errors have a repeatable component alongside weaker margin agreement. The projected core reduces middle error and raises margin agreement while leaving the middle below both endpoint correlations.

Reconstructed all 360 D values from the matched comparisons. Graph comparisons and splits sharing recordings are statistically dependent. These descriptive results do not identify a physical cause. Next check whether averaging the two evaluation score matrices conditional on one training repeat substantially closes the dip and whether persistently inverted comparisons remain.
