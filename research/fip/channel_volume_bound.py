"""Conservative ratio bounds from the joint FIP-67 determinant boxes."""
import json
from itertools import product
from pathlib import Path

root = Path(__file__).parent
records = json.loads((root / "halfturn_mix.json").read_text())["rows"]
bound = -1/27
rows = []
for r in records:
    base, mix = r["branches"][""], r["mixture"]
    ratio = mix["point"]/base["point"]
    assert abs(ratio-r["ratio"]) < 1e-14
    interval = None
    if base["low"]*base["high"] > 0:
        quotients = [a/b for a,b in product((mix["low"],mix["high"]), (base["low"],base["high"]))]
        interval = [min(quotients),max(quotients)]
        assert interval[0] <= ratio <= interval[1]
    rows.append(dict(file=r["file"],ratio=ratio,below=ratio<bound,interval=interval,
                     certified_below=interval is not None and interval[1]<bound))
print(json.dumps(rows,indent=2))
