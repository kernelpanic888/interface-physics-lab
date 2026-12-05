# IPD-126 — Shortest-branch constant delay
Protocol bdc4921. 2,520 records, 166,320 block means. Every cosine change satisfies the analytic bound. Paired network medians, measured minus nominal opposed-minus-aligned fraction:

| Index | Repeat | Before | After | Positive network differences after |
|---|---:|---:|---:|---:|
|5|1|.072|.076|17/20|
|5|3|.098|.091|15/20|
|20|1|.284|.322|19/20|
|20|3|.405|.436|20/20|
|95|1|.303|.295|14/20|
|95|3|.227|.220|15/20|

Middle correction does not reduce the occupancy mismatch, increasing paired median gap in both repeats. Core-derived shortest-branch delays at middle have measured network median 47.2/45.9 microseconds and nominal 50.4/50.0 microseconds. Mean cosine difference likewise becomes more negative. This rejects a shortest-branch pure constant-delay correction as sufficient explanation, not arbitrary frequency-dependent phase shifts or the unobservable whole-core-cycle delay branch. No hardware delay calibration or intervention claimed.

Next: test whether the opposed half-phase is predominantly tied to alternate cycles of the core waveform using cycle-resolved peak sequences (independent of the half-band analytic phase), aligned by measured core-cycle phase. This distinguishes an estimator artifact from cycle alternation; it does not determine why alternation occurs.
