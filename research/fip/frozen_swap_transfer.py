"""FIP-33: carry the first delay's forecasts and observations without refitting."""
import json
from pathlib import Path
from statistics import mean
from math import sqrt

root = Path(__file__).resolve().parent
records = json.loads((root / "adjacent_swaps.json").read_text())["records"]
delays = sorted({p["delay"] for p in records})
baseline = {(p["a"], p["b"]): p for p in records if p["delay"] == delays[0]}
rows = []
for delay in delays[1:]:
    current = {(p["a"], p["b"]): p for p in records if p["delay"] == delay}
    assert current.keys() == baseline.keys()
    for pair, p in current.items():
        obs = p["observed"]
        forecasts = {"frozen": baseline[pair]["predicted"], "carry": baseline[pair]["observed"], "zero": 0}
        rows.append(dict(delay=delay, a=pair[0], b=pair[1], observed=obs, **forecasts,
                         errors={k: v-obs for k, v in forecasts.items()}))
assert len(rows) + len(baseline) == len(records)
rmse = {k: sqrt(mean(p["errors"][k]**2 for p in rows)) for k in forecasts}
small = [p for p in rows if abs(p["frozen"]) <= .05]
large = [p for p in rows if abs(p["frozen"]) >= .10]
summary = dict(reference=delays[0], test_delays=len(delays)-1, rmse=rmse,
               small=len(small), within=sum(abs(p["observed"])<=.05 for p in small),
               large=len(large), signs=sum(p["observed"]*p["frozen"]>0 for p in large))
(root / "frozen_swap_transfer.json").write_text(json.dumps(dict(summary=summary, rows=rows), indent=2)+"\n")
print(summary)
for pair in sorted(baseline):
    ps=[p for p in rows if (p["a"],p["b"])==pair]
    print(pair, baseline[pair]["predicted"], sum(abs(p["observed"])<=.05 for p in ps), min(p["observed"] for p in ps), max(p["observed"] for p in ps))
