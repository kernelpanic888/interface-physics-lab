"""Verify retained IPD-11 scores, coverage and conclusions."""
import csv
import hashlib
import json
from pathlib import Path
import zipfile

import numpy as np
from src.explanation import ranks

root = Path("results/IPD-11-20261203")
models = root / "models"
def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))

metrics = rows(models / "metrics.csv")
assert len(metrics) == 1584
keys = {(r["model"], int(r["seed"]), round(float(r["k"])*10), r["filter"], float(r["ridge"])) for r in metrics}
assert keys == {(m,s,k,f,r) for m in ("linear","circuit_sign_variant") for s in range(12)
                for k in range(11) for f in ("none","causal","forward_backward") for r in (.01,1e-6)}
adj = np.eye(5,k=1) + np.eye(5,k=-1)
for model, seed, k, filt, ridge in keys:
    with np.load(models / f"{model}-s{seed}-k{k}-{filt}.npz") as archive:
        j = (.01,1e-6).index(ridge)
        score = archive["scores"][j]
        assert np.isfinite(score).all()
        row = next(r for r in metrics if (r["model"],int(r["seed"]),round(float(r["k"])*10),r["filter"],float(r["ridge"])) == (model,seed,k,filt,ridge))
        assert abs(ranks(score,adj).mean()-float(row["D"])) < 1e-12
failures=rows(models/"failures.csv")
assert len(failures)==132
assert {(int(r["seed"]),round(float(r["k"])*10)) for r in failures if r["model"]=="circuit_literal" and r["exit_code"]=="5"} == {(s,k) for s in range(12) for k in range(11)}
for seed in range(12):
    with np.load(models/f"raw-circuit_sign_variant-seed-{seed}.npz") as archive:
        assert len(archive.files)==22
        for key in archive.files:
            x=archive[key]
            assert x.shape==(45000,5) and np.isfinite(x).all()
summary=json.loads((root/"summary.json").read_text())
contrasts=rows(root/"contrasts.csv")
assert len(contrasts)==144
for group in summary["summary"]:
    match=[r for r in contrasts if all(str(r[k])==str(group[k]) for k in ("model","filter","ridge"))]
    assert len(match)==12
    assert sum(r["valley"]=="True" for r in match)==group["valleys"]
    assert group["valleys"] < 9 and not group["sufficient_by_protocol"]
attribution=rows(root/"decomposition/attribution.csv")
assert len(attribution)==8 and all(float(r["edge_component"])<0 for r in attribution)
for row in attribution:
    assert abs(float(row["edge_component"])+float(row["competitor_component"])-float(row["D_change"]))<1e-12
manifest={}
for path in sorted(root.rglob("*")):
    if not path.is_file() or path.name=="verification.json":
        continue
    if path.suffix==".npz":
        with zipfile.ZipFile(path) as archive:
            assert archive.testzip() is None
    with path.open("rb") as stream:
        manifest[str(path.relative_to(root))]=hashlib.file_digest(stream,"sha256").hexdigest()
(root/"verification.json").write_text(json.dumps({"status":"PASS","model_scores":len(metrics),"failures":len(failures),"files":manifest},indent=2)+"\n")
print(f"Verified {len(metrics)} model scores, {len(failures)} failures and {len(manifest)} files")
