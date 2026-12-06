"""FIP-57: freeze word predictions by labels, then score run-2 counts."""
import hashlib
import json
import re
import sys
import zipfile
from collections import Counter
from pathlib import Path
import numpy as np
from ion_readout_transfer import short_word

root=Path(__file__).resolve().parent
def load(name):
    return json.loads((root/name).read_text())
train=load("fingerprint_forecast.json")
old=load("fingerprint_result.json")
forbidden=set(train["used"])|set(old["used"])
out=root/"empirical_composition_forecast.json"
mode=sys.argv[1]
assert mode in ("design","score")
archive=Path(sys.argv[2])
with archive.open("rb") as f:
    assert hashlib.file_digest(f,"md5").hexdigest()=="ee8d28b70563f008abada3397717f75c"
def read():
    d={}
    with zipfile.ZipFile(archive) as z:
        name,=[n for n in z.namelist() if n.endswith("/gst/experiment/data/2/data/dataset.txt")]
        with z.open(name) as stream:
            word=None
            for line in stream:
                text=line.decode().strip()
                if not text or text.startswith("#"):
                    continue
                if ":" not in text:
                    word=short_word(re.sub(r"\(((?:G[ixy])+)\)(?!\^)",r"\1",text),257)
                    if word is not None:
                        d.setdefault(word,None)
                elif mode=="score" and word is not None:
                    if text.startswith("outcomes:"):
                        outcomes=np.fromstring(text.split(":",1)[1],sep=" ",dtype=int)
                    elif text.startswith("repetitions:"):
                        reps=np.fromstring(text.split(":",1)[1],sep=" ",dtype=int)
                        assert len(reps)==len(outcomes) and np.all(reps>0)
                        pair=(int(reps[outcomes==0].sum()),int(reps.sum()))
                        assert d[word] in (None,pair)
                        d[word]=pair
    return d

data=read()
if mode=="design":
    maps={g:[None]*6 for g in "xy"}
    for r in train["forecasts"]:
        m=maps[r["g"]]
        m[r["anchor"]]=r["anchor_result"]["label"]
        m[r["partner"]]=r["prediction"]
    opp=train["opposites"]
    for m in maps.values():
        assert sorted(m)==list(range(6)) and all(m[opp[i]]==opp[m[i]] for i in range(6))
    identity=tuple(range(6))
    group={identity}
    pending=[identity]
    while pending:
        t=pending.pop()
        for m in maps.values():
            u=tuple(m[i] for i in t)
            if u not in group:
                group.add(u)
                pending.append(u)
    def predict(w):
        i=0
        for g in w:
            i=maps[g][i]
        return i
    rows=[]
    for w in sorted(data,key=lambda x:(len(x),x)):
        triplet={w,w+"x",w+"y"}
        if 2<=len(w)<=256 and "i" not in w and triplet<=data.keys() and triplet.isdisjoint(forbidden):
            rows.append(dict(word=w,pred=predict(w),reverse=predict(w[::-1])))
    result=dict(maps=maps,group_size=len(group),orbit=sorted({t[0] for t in group}),excluded=sorted(forbidden),rows=rows)
    print(result["maps"],len(group),result["orbit"],len(rows))
    out.write_text(json.dumps(result,indent=2)+"\n")
else:
    design=load(out.name)
    observed={}
    def fp(w):
        words=[w,w+"x",w+"y"]
        observed.update({k:data[k] for k in words})
        return np.array([data[k][0]/data[k][1] for k in words])
    refs=np.array([fp(w) for w in train["preps"]])
    assert np.allclose(refs,old["reference"])
    rows=[]
    use=Counter()
    for r in design["rows"]:
        w=r["word"]
        use.update([w,w+"x",w+"y"])
        distances=np.linalg.norm(refs-fp(w),axis=1)
        indices=np.argsort(distances)
        i=int(indices[0])
        margin=float(distances[indices[1]]-distances[i])
        rows.append(dict(**r,measured=i if margin>0 else None,distance=float(distances[i]),margin=margin))
    assert set(use).isdisjoint(design["excluded"])
    def summary(rs):
        return dict(n=len(rs),correct=sum(r["pred"]==r["measured"] for r in rs),reverse=sum(r["reverse"]==r["measured"] for r in rs))
    diff=[r for r in rows if r["reverse"]!=r["pred"]]
    report=dict(all=summary(rows),different_order=summary(diff),unique_circuits=len(use),shared=sum(v>1 for v in use.values()),
                lengths={str(n):summary([r for r in rows if len(r["word"])==n]) for n in sorted({len(r["word"]) for r in rows})})
    print(report)
    (root/"empirical_composition_result.json").write_text(json.dumps(dict(summary=report,counts=observed,rows=rows),indent=2)+"\n")
