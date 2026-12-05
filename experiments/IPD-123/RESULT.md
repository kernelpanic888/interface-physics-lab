# IPD-123 — Common marginal support
Frozen protocol 4582063. 665,280 predictions scanned, 2,880 aggregate rows. Same and cross models evaluated on identical feature-selected rows; all 20 middle networks retain some full common support. Median cross-mode extra MSE at middle, nominal→measured:

| Repeat | Horizon | History all | History common | History full common | Core all | Core full common |
|---|---:|---:|---:|---:|---:|---:|
|1|10ms|16.8%|4.9%|3.1%|204.9%|16.3%|
|1|30ms|12.0%|3.7%|5.9%|263.8%|25.5%|
|3|10ms|27.2%|9.7%|20.2%|210.8%|44.0%|
|3|30ms|17.1%|13.2%|18.8%|189.8%|37.7%|

Median retained measured fraction .50/.45 for history common and .136/.169 for full common. Large cross-domain deficit is greatly reduced on selected overlapping covariates, but residual deficits persist and most measured blocks are excluded. Reverse transfer also remains worse (median full common core extra MSE 38–78%). Marginal matching cannot establish joint support or causal equivalence, and selection changes evaluation population. No physical origin identified.

Next: compare direct raw core observables between actual and simulated leaf response (same measured drive) using fixed prefix estimates and inspect which features account for missing overlap. 
