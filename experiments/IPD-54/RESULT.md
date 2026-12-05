# IPD-54 — Averaging scores deepens the middle dip

Mean change in D from averaging two held-out score matrices before ranking, compared with averaging the two separate D values. Each mean uses the 30 configuration-by-training-repeat combinations.

| Model | Weak ΔD | Middle ΔD | Strong ΔD | Dip depth before | Dip depth after |
|---|---:|---:|---:|---:|---:|
| Raw | +.00899 | −.01991 | +.01494 | .17764 | .21249 |
| Projected core | +.01478 | −.00208 | +.01119 | .05248 | .06574 |

Raw middle D falls from .48319 to .46328. With the projected core it moves from .55965 to .55758. The raw dip appears in all 30 cases before and after averaging, and the core dip count rises from 22 to 25.

Across all six directed splits, 391 of 6,948 raw middle comparisons remained strictly inverted, weighted fraction .05900. The projected core leaves 299 strictly inverted, weighted fraction .04291. Persistent inversion is more common at the strong anchor despite its lower overall error. The six splits share recordings, and the persistent comparisons are descriptive. All 360 input D values were replayed before aggregation.

Next inspect the discordant comparisons where one held-out recording ranks the edge correctly and the other does not. Averaging can change D only through discordance or ties. Compare the positive and negative margin magnitudes at each anchor to explain the observed direction of the pooling change.
