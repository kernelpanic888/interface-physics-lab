# The half-turn witness in a different time-resolved ion experiment
From Proctor et al. [experimental source](https://doi.org/10.5281/zenodo.4033077), [paper](https://doi.org/10.1038/s41467-020-19074-4), both original experimental GST runs contained the four frozen words. Exclude reduced/reprocessed versions of the same acquisition. Run 1 had 300 ordered passes and run 2 had 328. Each target word had one binary outcome per pass. The four timestamps within a pass spanned at most 0.20 s and 1.0 s respectively; every four-word time window ended before the next began. Total spans were about 5.4 and 40.0 hours. These are matched passes, not simultaneous observations.

| Signed outcome-zero change (pp) | Run 1 | Run 2 |
|---|---:|---:|
| Final Y, full run | −4.67 | +3.35 |
| Direct, full run | −97.33 | −97.87 |
| Final Y, eight-block range | −16.22 to +13.51 | −19.51 to +21.95 |
| Final Y, leave-one-block-out range | −7.22 to −3.04 | +0.70 to +6.62 |
| Blocks passing both point thresholds | 1/8 | 3/8 |

Both full-run point estimates satisfy the descriptive 5/25 pp margins, but deleting one block can change the small-contrast classification in either run. The large direct shift clears 25 pp in every block. A block has only 37–41 shots per target word; these results alone cannot distinguish drift from shot fluctuations or establish equivalence with confidence. These are new source records on an ion, not repeats from the FIP-52 transmon; nothing here validates independence of those transmon shots. Our four short circuits were not chosen to detect all drifts investigated by the original authors.

Retrieve the ZIP via the linked DOI; verified Zenodo MD5 ee8d28b70563f008abada3397717f75c and byte size 331358713, SHA-256 and exact members in chronological_witness.json. Original ZIP retained locally in outputs/tmi-interface-principle/sources/zenodo4033077. The receipt includes timestamps and shot outcomes for every retained word. Reproduce with chronological_witness.py ARCHIVE and plot_chronological_witness.py.
