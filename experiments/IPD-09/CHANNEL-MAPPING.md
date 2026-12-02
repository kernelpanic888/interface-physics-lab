# Channel↔node mapping source audit — 2026-12-03

Sources: https://zenodo.org/records/3521009 and https://pmc.ncbi.nlm.nih.gov/articles/PMC6961064/ (original Data in Brief article, DOI 10.1016/j.dib.2019.105012). HTTP snapshots and Zenodo metadata saved in evidence/sources.

Zenodo and article §2 describe 28 node second-variable recordings arranged in columns and separate Net_R.dat structure files. Article §2.3 describes acquisition through AI0–AI27. Structure.zip contains numeric edge lists; complete labels 1–28 decode without score-based relabelling. This supports intended structure/dynamics pairing but does not explicitly identify column j with graph node j or supply a port↔node table. No independently checked wiring map found in these inspected materials. Identity mapping remains an explicit unverified assumption; not disproved, not established by numerical agreement.

Index discrepancy retained: Fig3 caption names ST_1_1 at zero coupling, whereas §2 and Zenodo state X=0 is minimum coupling. Analysis follows explicit file-index convention, without silent relabelling. No absolute calibration inferred.

Permutation sensitivity is a separate numerical negative control and cannot establish the true mapping. No graph-fit permutation optimization is used.

Further source-access limitation: PMC supplementary ZIP and figure7 subpage returned a recaptcha page in the web tool. The main article text was obtained. No claim is made to have audited inaccessible supplementary content or the wiring diagram visually. This is an evidence gap, not evidence that no mapping exists anywhere.
