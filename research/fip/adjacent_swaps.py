"""Reproduce the FIP-32 contrasts from the published FIP-07 receipt."""
import json
from itertools import combinations
from math import sqrt
from pathlib import Path
from statistics import mean

root = Path(__file__).resolve().parent
receipt = json.loads((root / "gst_structure_audit.json").read_text())
records = []
wins = 0
for row in receipt["rows"]:
    outcomes = {p["sequence"]: p for p in row["predictions"]}
    local = []
    for a, b in combinations(sorted(outcomes), 2):
        x = [a[i:i+2] for i in range(0, len(a), 2)]
        if len(a) != len(b):
            continue
        for i in range(len(x)-1):
            swapped = x[:i] + [x[i+1], x[i]] + x[i+2:]
            if "".join(swapped) == b:
                obs, pred = (outcomes[a][k] - outcomes[b][k]
                             for k in ("observed", "predicted"))
                local.append(dict(a=a, b=b, delay=row["delay"], observed=obs, predicted=pred))
                break
    if local:
        wins += sum((p["observed"]-p["predicted"])**2 for p in local) < sum(p["observed"]**2 for p in local)
    records.extend(local)
material = [p for p in records if abs(p["predicted"]) >= .1]
summary = dict(pairs=len({(p["a"],p["b"]) for p in records}), delays=len(receipt["rows"]),
               model_rmse=sqrt(mean((p["observed"]-p["predicted"])**2 for p in records)) if records else None,
               zero_rmse=sqrt(mean(p["observed"]**2 for p in records)) if records else None,
               delay_wins=wins, material=len(material),
               sign_hits=sum(p["observed"]*p["predicted"]>0 for p in material),
               sign_ties=sum(p["observed"]==0 for p in material))
(root / "adjacent_swaps.json").write_text(json.dumps(dict(summary=summary, records=records), indent=2)+"\n")
print(summary)
