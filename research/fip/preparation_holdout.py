"""Cross-fit FIP-12 directions on individual held-out preparation labels."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np


def relative_matrix(record, rows, columns):
    assert set(record["row_order"]) == set(rows)
    assert set(record["col_order"]) == set(columns)
    matrix = np.asarray(record["matrix"], dtype=float).reshape(16, 16)
    return matrix[np.ix_([record["row_order"].index(k) for k in rows],
                         [record["col_order"].index(k) for k in columns])]


def cross_fit(deltas, columns):
    results = []
    for holdout, label in enumerate(columns):
        training = np.delete(deltas[1], holdout, axis=1)
        vectors, spectrum, _ = np.linalg.svd(training, full_matrices=False)
        ranks = [14, 13, 12, 0, 1, 2]
        weights = vectors[:, ranks].T.copy()
        for w in weights:
            if w[np.argmax(abs(w))] < 0:
                w *= -1
        results.append(dict(label=label, spectrum=spectrum.tolist(), weights=weights.tolist(),
                            drift={n: (weights @ matrix[:, holdout]).tolist()
                                   for n, matrix in deltas.items()}))
    drift = np.array([[fold["drift"][n] for n in sorted(deltas)] for fold in results])
    rms = np.sqrt(np.mean(drift**2, axis=0))
    return dict(folds=results, counts=sorted(deltas), rms=rms.tolist(),
                passes=(rms <= .05).all(axis=0).tolist(),
                outside=np.any(abs(drift) > .05, axis=1).sum(axis=0).tolist(),
                squared_error=(drift**2).sum(axis=(0, 1)).tolist(), predictions=16*len(deltas))


def run(path):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest == "e865d4209dc36fb9f2053b4d19e418b0005f620bc1d0f918cd6a7275797461e9"
    families = []
    with ZipFile(path) as archive:
        inventory = {}
        for file in sorted(archive.namelist()):
            if "/tomographic_data_" not in file:
                continue
            records = json.loads(archive.read(file))["process_matrices"]
            ref = next(r for r in records if r["identifier"] == "gram_matrix")
            rows, cols = ref["row_order"], ref["col_order"]
            reference = relative_matrix(ref, rows, cols)
            inventory[file] = dict(labels=cols, records=len(records))
            for record in records:
                relative_matrix(record, rows, cols)
            for name in sorted({r["identifier"] for r in records}):
                group = [r for r in records if r["identifier"] == name]
                if len(group) < 2:
                    continue
                key = "layers" if "layers" in group[0]["parameters"] else "repetitions"
                deltas = {int(r["parameters"][key]): np.delete(relative_matrix(r, rows, cols)
                          - reference, rows.index("II"), axis=0) for r in group}
                assert len(cols) == len(set(cols)) == 16 and len(deltas) == len(group)
                families.append(dict(dataset=file, operation=name, **cross_fit(deltas, cols)))
    assert len(families) == 8
    return dict(archive_sha256=digest, inventory=inventory, families=families)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    print(json.dumps(run(parser.parse_args().archive), indent=2, allow_nan=False))
