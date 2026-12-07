"""Audit every recorded long odd pure-X numerator in the pinned ion archive."""
import hashlib
import json
import sys
from pathlib import Path
from statistics import mean

import numpy as np
from ion_readout_transfer import read

root = Path(__file__).parent


def cosine(matrix, baseline):
    transfer = np.linalg.solve(baseline.T, matrix.T).T
    determinant = np.linalg.det(transfer)
    if determinant <= 0:
        return None
    return float(np.trace(transfer) / (2 * np.sqrt(determinant)))


def analyze(path):
    counts = read(path, sys.maxsize)
    pure = {len(word): k / total for word, (k, total) in counts.items()
            if not word.strip("x")}

    def matrix(n):
        return np.array([[pure[n+i+j] - pure[n+i+j+2] for i in range(2)]
                         for j in range(2)])

    base = matrix(0)
    one = cosine(matrix(1), base)
    angle = np.arccos(one) if one is not None and abs(one) <= 1 else None
    rows = []
    for n in sorted(pure):
        if n < 7 or n % 2 == 0 or any(n+i not in pure for i in range(5)):
            continue
        observed = cosine(matrix(n), base)
        row = dict(n=n, observed=observed)
        if observed is not None and angle is not None:
            row.update(nominal_error=abs(observed),
                       calibrated_error=abs(observed-np.cos(n*angle)))
        rows.append(row)
    scored = [row for row in rows if "nominal_error" in row]
    return dict(observed_lengths=sorted(pure), rows=rows,
                mae={key: mean(row[key] for row in scored) for key in
                     ("nominal_error", "calibrated_error")} if scored else None)


files = {}
for ref in json.loads((root / "ion_readout_transfer.json").read_text())["rows"]:
    path = Path(sys.argv[1]) / ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ref["sha256"]
    files[path.name] = analyze(path)
usable = [run["mae"] for run in files.values() if run["mae"] is not None]
print(json.dumps(dict(files=files, equal_file_mae={
    key: mean(run[key] for run in usable) for key in usable[0]
} if usable else None), indent=2))
