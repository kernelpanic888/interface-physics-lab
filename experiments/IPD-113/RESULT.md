# IPD-113 — Half-frequency phase switches and local amplitude minima

Protocol frozen in 8e1e666. Twenty networks; seven provisional leaf/parent pairs per network, two repeats, three anchors. 4,200 record-mode-seed rows; 21,790 transitions. Unique keys, residence fractions, event counts, spans and ratios independently reconciled. Input SHA-256 manifest preserved.

| Index | Response | Aligned | Opposed | Intermediate | Switches/record | Leaf minimum/reference median | Parent minimum/reference median |
|---|---|---:|---:|---:|---:|---:|---:|
|5|Measured|.2643|.3197|.4159|7.7214|.8261|.7886|
|5|Nominal raw|.3240|.2930|.3830|7.9482|.8341|.8122|
|20|Measured|.2758|.6049|.1193|7.0821|.4302|.9961|
|20|Nominal raw|.4051|.3906|.2043|7.4000|.6053|.9963|
|95|Measured|.5449|.4358|.0193|.8500|.3680|.3779|
|95|Nominal raw|.9799|.0058|.0142|.1857|.2382|.1918|

Zero-phase nominal filter produces essentially identical values (full table in CSV). Fractions average across records; ratios are pooled event medians relative to all same-span windows within each record. Median transition span is 3 blocks (30 ms) for each condition. Opposed versus aligned arrival counts at index 20 are 3.525 versus 3.557 per measured record; corresponding nominal counts 3.721 versus 3.679. Arrival counts are necessarily nearly balanced for alternating two-state transitions and do not explain the occupancy imbalance.

Measured middle-regime switches coincide with low leaf half-band amplitude, but not low parent amplitude. This signature is also present, more weakly, in the driven nominal model, despite its failure to reproduce the dominant opposed residence. This distinguishes transition-local amplitude loss from the still-unexplained bias in phase residence. It does not establish that the amplitude loss initiates a switch: analytic phase is unreliable near amplitude minima and the offline bandpass mixes neighboring times. No causal physical mechanism established. Channel-to-node map remains provisional.

Next: quantify direction-specific residence and risk-normalized switching, with explicit handling of intermediate blocks and record boundaries; test whether the measured middle occupancy reflects longer antipodal residence rather than preferential initialization.
