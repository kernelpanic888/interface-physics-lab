# IPD-171 — Antipodal groups favor opposing edges but are not static maximum cuts
21 distinct graph maximum cuts solved exactly by MILP (ER=R1), optimum edge proportions .7679–.9286. 251 record ×9 observed/permutation rows (2,259). Predeclared antipodal sample gate; no valid weak samples, retained as unavailable.

|Domain / anchor|Observed cut|Degree-null cut|Regret to exact optimum|Improving-vertex fraction|Locally maximal samples|
|---|---:|---:|---:|---:|---:|
|Measured middle|.59134|.50847|.28779|.24361|0|
|Measured strong|.23525|.42883|.64372|.76228|0|
|Prior rate1 ascending middle|.60041|.49089|.27715|.19486|.07143|
|Preferred .9 ascending middle|.60125|.50401|.27830|.25413|0|
|Preferred .9 constant middle|.55808|.50574|.31990|.27418|0|
|SW external index3 middle|.58297|.51944|.18489|.16812|0|
|SW external index19 strong|.19643|.47321|.57143|.82143|0|

For every original graph, mean middle cut exceeds strong, regret lower, and fewer improving vertices; 39/40 middle and36/40 strong records have valid samples. Mean cut excess over degree-permuted labels persists. Yet about 24% of vertices have an improving single-spin flip at middle, no sample is a global or local maximum cut on measured original, and SW has same failure. ER index1 at different core level has no valid gate samples; index2 only3.5%, both reported. Thus simple static all-edges-antiferromagnetic energy minimization is not an adequate explanation. The model also has nonequilibrium/nonoptimal cuts and history shifts the actual cut relative to fixed gain. Graph phase ordering is real descriptive evidence under assumed mapping, but graph cut is not identified physical Hamiltonian.

Next: complete refined whole-network and smooth-law Floquet tests. Investigate actual dynamical phase response, rather than assume static energy minimization. IPD170 specifies missing hardware intervention evidence.
