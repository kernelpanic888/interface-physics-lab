"""One-sided systematic envelope on the FIP-73 joint count-mean event."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

root = Path(__file__).parent
rows = json.loads((root/"calibrated_photon_pair.json").read_text())["axes"]
tail = .025 / (4 * len(rows))
odds = []
for r in rows.values():
    n = np.asarray(r["raw"])
    lower = chi2.ppf(tail,2*n)/2
    upper = chi2.isf(tail,2*(n+1))/2
    like_min = lower[[0,3]].sum() - 2*sum(r["accidentals"])
    assert like_min > 0
    odds.append(upper[[1,2]].sum()/like_min)
odds = np.array(odds)

def sum_bound(ratio, leakage):
    routed_odds = ratio*odds
    return float(np.minimum(1,routed_odds/(1+routed_odds)/(1-leakage)).sum())

nominal = 1.0146/.9195
thresholds = {e:brentq(lambda r:sum_bound(r,e)-.5,1,100) for e in (0,.02,.1,.25,.5)}
points = []
for r in (nominal,2*nominal):
    upper_sum = sum_bound(r,.02)
    points.append(dict(R=r,e=.02,unlike_sum_upper=upper_sum,weight_upper=(upper_sum-.5)/4))
print(json.dumps(dict(odds_upper=odds.tolist(),critical_R=thresholds,
                      critical_e_at_nominal=brentq(lambda e:sum_bound(nominal,e)-.5,0,.99),
                      points=points),indent=2))
