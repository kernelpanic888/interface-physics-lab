# IPD-41 — Middle benefit mostly survives time-causal filtering

| Band feature | Weak mean delta D | Middle | Strong | Middle gains |
|---|---:|---:|---:|---:|
| Forward only | −.05219 | +.07755 | +.00905 | 9/10 |
| Forward-backward | −.05476 | +.07987 | −.00085 | 10/10 |

R12 middle fell .0131 with the forward filter, versus a gain of .0188 with the two-sided filter. Neither comparison isolates the role of phase: forward-backward also changes magnitude response, and both differ from IPD-40's exact Fourier projections and preprocessing. Both use the same calibration on repeat-1 training targets and the unchanged full-voltage target. Forward features need no future test samples, but the analysis uses prior training data from the three known anchors and evaluates offline on previously inspected configurations. This is not a prospective evaluation. Mapping remains assumed.

All forward filter prefixes matched recalc on truncated inputs. All 30 baselines replayed IPD-40. All 90 D means matched 42 retained edge ranks each.
