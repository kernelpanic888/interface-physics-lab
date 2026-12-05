"""Measure spatial covariance concentration without graph labels."""
import csv
import json
from pathlib import Path

import numpy as np

from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique

bands = ((250, 499), (500, 749), (750, 999), (1150, 1180))
out = Path("results/IPD-57-spatial-rank")
out.mkdir(exist_ok=False)
rows, inputs = [], {}
for number in range(11, 21):
    network = f"R{number}"
    for index in (5, 20, 95):
        for repeat in (1, 2, 3):
            root = Path("data/raw/ipd51" if repeat == 2 else "data/raw/ipd09")
            path = unique(root / network, f"ST_{index}_{repeat}.dat")
            inputs[str(path)] = digest(path)
            voltage = load(path)
            assert voltage.shape == (30000, 28)
            spectrum = np.fft.rfft(voltage, axis=0)
            for low, high in bands:
                selected = spectrum[low:high+1]
                covariance = (selected.conj().T @ selected).real * 2 / len(voltage)**2
                assert np.all(covariance.diagonal() > 0)
                spread = np.sqrt(covariance.diagonal())
                for scale, matrix in (
                    ("voltage", covariance),
                    ("unit", covariance / np.outer(spread, spread)),
                ):
                    eigenvalues = np.linalg.eigvalsh(matrix)
                    np.testing.assert_allclose(eigenvalues.sum(), np.trace(matrix), rtol=1e-12)
                    assert eigenvalues.min() >= -1e-12 * eigenvalues.max()
                    weights = eigenvalues / eigenvalues.sum()
                    rows.append(dict(network=network,index=index,repeat=repeat,band=f"{low}-{high}",
                                     scale=scale,leading=weights[-1],
                                     participation=1/(weights @ weights),band_power=np.trace(covariance)))
assert len(rows) == 720 and len(inputs) == 90
with (out/"metrics.csv").open("w") as stream:
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
(out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
