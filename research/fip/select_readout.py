"""FIP-36. Run with the path to the Zenodo 5146074 archive."""
import hashlib
import json
import re
import sys
import zipfile
from pathlib import Path
from statistics import mean

import numpy as np

root = Path(__file__).resolve().parent
archive = Path(sys.argv[1])
digest = hashlib.sha256(archive.read_bytes()).hexdigest()
assert digest == "e3735bfc0d279f4bb9c477297610e686f098f64dc20c6c80b6c0b86d3414e794"
with zipfile.ZipFile(archive) as source:
    member, = [name for name in source.namelist() if name.endswith("no_Iz.txt")]
    header, *lines = source.read(member).decode().splitlines()
delays = list(map(int, re.findall(r"delay_(\d+) 0 count", header)))
counts = {}
for line in lines:
    if not line.strip() or line.startswith("#"):
        continue
    label, *values = line.split()
    word = "".join(re.findall(r"G([ixy])", label))
    assert re.sub(r"[(){}]", "", label) == "".join("G"+g for g in word)
    arr = np.asarray(values, dtype=int).reshape(len(delays), 2)
    assert np.all(arr >= 0) and np.all(arr.sum(axis=1)>0)
    if word in counts:
        assert np.array_equal(counts[word], arr)
    counts[word] = arr
fid = ["", "xx", "xxx", "yyy"]
train = {p+g+m for p in fid for m in fid for g in ["","i","x","y"]}
ref = delays.index(min(delays))
cal = {w: counts[w][ref,0]/counts[w][ref].sum() for w in train}
def gram(g):
    return np.array([[cal[p+g+m] for p in fid] for m in fid])
base = gram("")
assert np.linalg.matrix_rank(base) == 4
inverse = np.linalg.inv(base)
operators = {g:gram(g) @ inverse for g in "ixy"}
def predict(word):
    state = base[:,0]
    for g in word:
        state = operators[g] @ state
    return float(state[0])

suffixes = sorted(w[2:] for w in counts if w.startswith("xy") and "yx"+w[2:] in counts
                  and w not in train and "yx"+w[2:] not in train)
assert "" in suffixes
pred = {s:predict("xy"+s)-predict("yx"+s) for s in suffixes}
choices = [s for s in suffixes if s]
winner = min(choices, key=lambda s:(-abs(pred[s]),len(s),s))
rows=[]
for i,d in enumerate(delays):
    if i == ref:
        continue
    def observed(word):
        return float(counts[word][i,0]/counts[word][i].sum())
    obs = {s:observed("xy"+s)-observed("yx"+s) for s in suffixes}
    best = max(abs(obs[s]) for s in choices)
    rows.append(dict(delay=d, observed=obs, regret=best-abs(obs[winner]),
                     advantage_over_uniform=abs(obs[winner])-mean(abs(obs[s]) for s in choices)))
summary = dict(reference=delays[ref],calibration_words=len(train),condition=float(np.linalg.cond(base)),
               selected=winner, forecasts=pred, test_settings=len(rows),
               mean_observed={s:mean(r["observed"][s] for r in rows) for s in suffixes},
               beats_bare=sum(abs(r["observed"][winner])>abs(r["observed"][""]) for r in rows),
               best=sum(r["regret"]==0 for r in rows), within=sum(r["regret"]<=.05 for r in rows),
               regret=mean(r["regret"] for r in rows), advantage_over_uniform=mean(r["advantage_over_uniform"] for r in rows))
print(json.dumps(summary,indent=2))
(root/"select_readout.json").write_text(json.dumps(dict(summary=summary,sha256=digest,member=member,calibration=cal,rows=rows),indent=2,sort_keys=True)+"\n")
