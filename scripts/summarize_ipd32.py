"""Combine frozen IPD-31 and IPD-32 holdout decisions without pooling edges."""
import csv
from pathlib import Path
from statistics import mean

rows = []
for stage, expected in ((31, ["R15", "R16"]), (32, ["R17", "R18", "R19", "R20"])):
    directory = Path(f"results/IPD-{stage}-holdout")
    with (directory / "evaluation.csv").open() as stream:
        batch = list(csv.DictReader(stream))
    assert sorted(row["network"] for row in batch) == expected
    for row in batch:
        weak, middle, strong = (float(row[key]) for key in ("weak", "middle", "strong"))
        passed = middle > 0 and min(weak, strong) >= -.02
        assert row["passed"] == str(passed)
        rows.append(dict(stage=stage, network=row["network"], weak=weak, middle=middle,
                         strong=strong, passed=passed))

output = Path("results/IPD-32-holdout/combined-R15-R20.csv")
with output.open("x") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)

for stage in (31, 32, None):
    group = [row for row in rows if stage is None or row["stage"] == stage]
    print(f"{stage or 'combined'}: {sum(row['passed'] for row in group)}/{len(group)} passed")
    print("Mean deltas:", [mean(row[key] for row in group) for key in ("weak", "middle", "strong")])
