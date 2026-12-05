# IPD-118 — Conditional amplitude drift
Frozen protocol 7e2d3fd. 4,200 records ×16 bins =67,200 rows. Initial local and parent amplitude quartiles; next 10 ms normalized leaf-envelope change. No future-state selection.

| Index | Mode | Repeat | Eligible records | Positive network medians | Median difference |
|---|---|---|---:|---:|---:|
|5|Measured|1|98|14/20|.1414|
|5|Measured|3|100|11/20|.0163|
|20|Measured|1|125|14/20|.0663|
|20|Measured|3|127|13/20|.0470|
|20|Raw|1|268|3/20|-.1054|
|20|Raw|3|263|6/20|-.0759|
|95|Measured|1|17|2/8|-.0417|
|95|Measured|3|18|7/9|.0205|

All anchors and filter modes retained. Middle direction differs between measured and nominal response on both repeats at population median, but is not universal across networks. Weak anchor also exhibits positive measured drift, so this difference alone does not establish middle specificity. Coarse bins cannot eliminate residual amplitude confounding; offline phase labels and delayed envelopes limit temporal interpretation. No physical cause proven.

Next: compare empirical drift using continuous local/parent amplitude adjustment and phase estimated without future samples, with cross-repeat validation. 
