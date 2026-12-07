"""Score a fixed parity rule on all observed even-length ion contrasts."""
import hashlib
import json
import math
import sys
from pathlib import Path
from statistics import mean

from ion_readout_transfer import read

root = Path(__file__).parent
rows = json.loads((root / "ion_readout_transfer.json").read_text())["rows"]
runs = {}
for ref in sorted(rows, key=lambda row: row["file"]):
    path = Path(sys.argv[1]) / ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ref["sha256"]
    runs[path.name] = {len(word): count for word, count in read(path, sys.maxsize).items()
                       if not word.strip("x")}

anchor_file, *targets = runs
pairs = {f: sorted(n for n in runs[f] if n % 2 == 0 and n+2 in runs[f]) for f in targets}
family = 1 + sum(map(len, pairs.values()))


def contrast(file, n):
    a, b = [runs[file][i] for i in [n, n+2]]
    delta = a[0]/a[1] - b[0]/b[1]
    radius = math.sqrt(.5*(1/a[1]+1/b[1])*math.log(2*family/.05))
    return dict(n=n, first=a, second=b, delta=delta, radius=radius,
                resolved=abs(delta)>radius)


anchor = contrast(anchor_file, 0)
assert anchor["delta"] != 0
s = 1 if anchor["delta"] > 0 else -1
files = {}
for file, starts in pairs.items():
    tests = []
    for n in starts:
        row = contrast(file, n)
        pred = s*(-1)**(n//2)
        row.update(predicted=pred, correct=pred*row["delta"]>0,
                   constant_correct=s*row["delta"]>0)
        tests.append(row)
    files[file] = dict(tests=tests, available_lengths=sorted(runs[file]))
combined = [r for f in files.values() for r in f["tests"]]
summary = dict(total=len(combined), correct=sum(r["correct"] for r in combined),
               constant_correct=sum(r["constant_correct"] for r in combined),
               resolved=sum(r["resolved"] for r in combined),
               resolved_wrong=sum(r["resolved"] and not r["correct"] for r in combined))
for key in ("correct","constant_correct"):
    summary["equal_file_"+key] = mean(mean(r[key] for r in f["tests"]) for f in files.values())
print(json.dumps(dict(anchor_file=anchor_file, anchor=anchor, files=files, summary=summary), indent=2))
