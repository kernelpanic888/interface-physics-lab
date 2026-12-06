"""Descriptive isotropic controls for the FIP-16 held-out preparation test."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from preparation_holdout import relative_matrix


def unit_vectors(rng, shape):
    samples = rng.normal(size=shape)
    return samples / np.linalg.norm(samples, axis=-1, keepdims=True)


def summarize(worst, candidates):
    return dict(passing=int(np.sum(worst <= .05)),
                quantiles=np.quantile(worst, [.05, .5, .95]).tolist(),
                fraction_at_or_below=[float(np.mean(worst <= x)) for x in candidates])


def audit(path):
    previous = json.loads(Path(__file__).with_name("preparation_holdout.json").read_text())
    assert hashlib.sha256(path.read_bytes()).hexdigest() == previous["archive_sha256"]
    rng = np.random.Generator(np.random.PCG64(1701))
    fixed = unit_vectors(rng, (10000, 15))
    split = unit_vectors(rng, (10000, 16, 15))
    results = []
    with ZipFile(path) as archive:
        for family in previous["families"]:
            records = json.loads(archive.read(family["dataset"]))["process_matrices"]
            ref = next(r for r in records if r["identifier"] == "gram_matrix")
            rows, cols = ref["row_order"], ref["col_order"]
            base = relative_matrix(ref, rows, cols)
            fixed_scores, split_scores, isotropic = [], [], {}
            for r in records:
                if r["identifier"] != family["operation"]:
                    continue
                params = r["parameters"]
                count = int(params.get("layers", params.get("repetitions")))
                change = np.delete(relative_matrix(r, rows, cols) - base, rows.index("II"), axis=0)
                mean_square = np.linalg.norm(change, "fro")**2 / change.size
                basis = [(e @ change)**2 for e in np.eye(15)]
                assert np.isclose(np.mean(basis), mean_square)
                isotropic[count] = float(mean_square)
                for drift, scores in ((fixed @ change, fixed_scores),
                                      (np.einsum("bji,ij->bj", split, change), split_scores)):
                    scores.append(np.sqrt(np.mean(drift**2, axis=1)))
            assert sorted(isotropic) == family["counts"]
            candidates = np.max(np.array(family["rms"])[:, :3], axis=0)
            results.append(dict(operation=family["operation"], dataset=family["dataset"],
                                isotropic_mean_square=isotropic, candidates=candidates.tolist(),
                                fixed=summarize(np.max(fixed_scores, axis=0), candidates),
                                split=summarize(np.max(split_scores, axis=0), candidates)))
    return dict(seed=1701, trials=10000, numpy=np.__version__, families=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    print(json.dumps(audit(parser.parse_args().archive), indent=2, allow_nan=False))
