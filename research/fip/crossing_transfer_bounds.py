"""Finite-cohort bounds for CP1 minus Rough, using printed precision."""
import json
from pathlib import Path
from decimal import Decimal

root = Path(__file__).parent
reference = json.loads((root / "mirror_scan.json").read_text())
# Table 3.2, PDF page 48. Values as printed, including trailing zeros.
cohorts = {
    108: ("0.1999", "0.0011", "0.19875", "0.00037"),
    204: ("0.19989", "0.00079", "0.19891", "0.00030"),
    300: ("0.20009", "0.00060", "0.19897", "0.00026"),
}


def rounded(value):
    centre = Decimal(value)
    half = Decimal(1).scaleb(centre.as_tuple().exponent) / 2
    return centre-half, centre+half


results = {}
for shots, values in cohorts.items():
    rough, rough_sd, cp, cp_sd = map(rounded, values)
    low, high = cp[0]-rough[1], cp[1]-rough[0]
    sd = cp_sd[1]+rough_sd[1]
    bounds = []
    for row in reference["rows"][1::2]:
        x = Decimal(str(row["command"]))
        margin = x-high if x > reference["crossing"] else low-x
        upper = sd**2/(sd**2+margin**2) if margin > 0 else Decimal(1)
        bounds.append(dict(command=float(x), max_disagreeing=int(50*upper)))
    results[shots] = dict(mean_interval=[float(low),float(high)], sd_upper=float(sd),
                          bounds=bounds)
print(json.dumps(results, indent=2))
