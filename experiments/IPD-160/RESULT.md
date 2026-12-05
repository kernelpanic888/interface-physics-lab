# IPD-160 — External analog index anchors do not reproduce original dip
Both original external ZIP archives and adjacency files match advertised sizes and MD5; SHA-256 manifests retained, both ZIP CRC scans pass. 202 actual signal records of 30,000×28 finite samples; 808 directional fits. Article says ST_0..99, archives contain ST_0..100; amendment before signal parsing preserves extra index. ER topology exactly equals old R1, SW has 56 edges/no leaves and differs from all old matrices. No exact byte/numerical equality in the ten available old R1 records compared at indices0/5/20/95; maximum mean absolute simultaneous sample correlation .00241. Thus ER is new recorded signals relative to tested files but not independent topology, and apparatus independence unknown.

|External|D5/20/95|Half signed graph margin5/20/95|Core order5/20/95|
|---|---|---|---|
|ER one step|.5683/.7458/.5977|+.0478/+.2598/+.0003|.8879/.9907/.9994|
|ER period-scaled lag3|.5607/.7365/.6367|same|same|
|SW lag1 (both modes)|.6385/.7563/.7096|+.3946/+.5352/+.0015|.9294/.9868/.9962|

Neither external network has the selected nominal-index D dip or negative middle/positive strong margin. At index20 core order is already ~.99, unlike original ~.83; the nominal coupling index is not transferable. Peak cycles/record are exactly350 across ER but 1163–1168 across SW; source's aggregate sampling description does not justify absolute frequency conversion. The period-scaled control addresses nominal sample-lag mismatch without inferring physical sampling rate. Existing original 20-network result remains bounded; no universal law.

Next: compare state rather than nominal index, with frozen core-only matching to measured R1 (ER) and original ensemble (SW), explicitly requiring .05 core-order support and retaining all eligible indices. No selection by D or half-phase. Hybrid records remain unexamined due total split archive sizes, source metadata retained.
