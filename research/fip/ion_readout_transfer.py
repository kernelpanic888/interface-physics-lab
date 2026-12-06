"""Score frozen FIP-36 maps against six pinned trapped-ion data files."""
from pathlib import Path
import json
import hashlib
import re
import sys
from statistics import mean

import numpy as np

root = Path(__file__).resolve().parent
reference = json.loads((root/"select_readout.json").read_text())
cal = reference["calibration"]
fid = ["", "xx", "xxx", "yyy"]
def gram(gate):
    return np.array([[cal[p+gate+m] for p in fid] for m in fid])
base = gram("")
ops = {g:gram(g) @ np.linalg.inv(base) for g in "ixy"}
def predict(word):
    state = base[:,0]
    for g in word:
        state = ops[g] @ state
    return float(state[0])

def short_word(label, max_length=6):
    if label == "{}":
        return ""
    expanded = re.sub(r"\(((?:G[ixy])+)\)\^(\d+)",lambda m:m[1]*int(m[2]),label)
    assert re.fullmatch(r"(?:G[ixy])+", expanded),label
    return expanded[1::2] if len(expanded)<=2*max_length else None

def read(path, max_length=6):
    counts = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        label, k, n, *_ = line.split()
        w = short_word(label, max_length)
        if w is None:
            continue
        k,n = float(k),float(n)
        assert k.is_integer() and n.is_integer() and 0<=k<=n and n>0
        prior_k, prior_n = counts.get(w, (0,0))
        counts[w] = (prior_k+int(k),prior_n+int(n))
    return counts

def main():
    paths=sorted(Path(sys.argv[1]).glob("20*.txt"))
    assert len(paths)==6 and all("-RB_" not in p.name for p in paths)
    runs={p.name:read(p) for p in paths}
    words=set.intersection(*(set(run) for run in runs.values()))
    suffixes=sorted(w[2:] for w in words if w.startswith("xy") and "yx"+w[2:] in words
                    and w not in cal and "yx"+w[2:] not in cal)
    assert "" in suffixes
    pred={s:predict("xy"+s)-predict("yx"+s) for s in suffixes}
    for s in set(pred)&reference["summary"]["forecasts"].keys():
        assert abs(pred[s]-reference["summary"]["forecasts"][s])<1e-10
    menu=[s for s in suffixes if s]
    winner=min(menu,key=lambda s:(-abs(pred[s]),len(s),s))
    rows=[]
    for path in paths:
        run=runs[path.name]
        def probability(w):
            k,n=run[w]
            return k/n
        obs={s:abs(probability("xy"+s)-probability("yx"+s)) for s in suffixes}
        uniform=mean(obs[s] for s in menu)
        rows.append(dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                         observed=obs,uniform=uniform,gain=obs[winner]-uniform,
                         regret=max(obs[s] for s in menu)-obs[winner],
                         counts={w:run[w] for s in suffixes for w in ("xy"+s,"yx"+s)}))
    result=dict(upstream="fc939f90f7a2b32a20aec34f36465259f38837a3",predicted=pred,winner=winner,rows=rows)
    (root/"ion_readout_transfer.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(pred,winner)
    for r in rows:
        print(r["file"],*[round(v,3) for v in (r["observed"][""],r["observed"][winner],r["gain"],r["regret"])])

if __name__ == "__main__":
    main()
