"""Recover a finite readout relation in run 1 and test it on run 2."""
import hashlib
import itertools
import re
import json
from pathlib import Path
import sys
import zipfile
import numpy as np
from ion_readout_transfer import short_word

root=Path(__file__).resolve().parent
mode=sys.argv[1]
assert mode in ("design","score")
archive=Path(sys.argv[2])
with archive.open("rb") as f:
    assert hashlib.file_digest(f,"md5").hexdigest()=="ee8d28b70563f008abada3397717f75c"
preps=["","x","xxx","y","yyy","xx"]
readouts=["","x","y"]
suffix="/gst/experiment/data/"+("1/all_circuits" if mode=="design" else "2")+"/data/dataset.txt"
def counts():
    result={}
    with zipfile.ZipFile(archive) as z:
        name,=[n for n in z.namelist() if n.endswith(suffix)]
        with z.open(name) as stream:
            word=None
            for line in stream:
                text=line.decode().strip()
                if not text or text.startswith("#"):
                    continue
                if ":" not in text:
                    word=short_word(re.sub(r"\(((?:G[ixy])+)\)(?!\^)",r"\1",text),5)
                elif word is not None and text.startswith("outcomes:"):
                    outcomes=np.fromstring(text.split(":",1)[1],sep=" ",dtype=int)
                elif word is not None and text.startswith("repetitions:"):
                    reps=np.fromstring(text.split(":",1)[1],sep=" ",dtype=int)
                    assert len(outcomes)==len(reps)
                    tally=(int(reps[outcomes==0].sum()),int(reps.sum()))
                    if word in result:
                        assert result[word]==tally, (text,word)
                    result[word]=tally
    return result
data=counts()
used={}
def fingerprint(w):
    words=[w+s for s in readouts]
    if not all(k in data for k in words):
        return None
    used.update({k:data[k] for k in words})
    return np.array([data[k][0]/data[k][1] for k in words])
refs=np.array([fingerprint(p) for p in preps])
refwords=set(used)
dist=np.linalg.norm(refs[:,None,:]-refs[None,:,:],axis=2)
opp=np.argmax(dist,axis=1)
margins=np.sort(dist,axis=1)[:,-1]-np.sort(dist,axis=1)[:,-2]
reciprocal=bool(all(opp[opp[i]]==i and opp[i]!=i and margins[i]>0 for i in range(6)))
result=dict(preps=preps,reference=refs.tolist(),opposites=opp.tolist(),margins=margins.tolist(),reciprocal=reciprocal)
def classify(p):
    v=fingerprint(p)
    if v is None:
        return dict(missing=[p+s for s in readouts if p+s not in data])
    ds=np.linalg.norm(refs-v,axis=1)
    order=np.argsort(ds)
    return dict(label=int(order[0]),distance=ds[order[0]],margin=ds[order[1]]-ds[order[0]],fingerprint=v.tolist(),
                overlaps_reference=[p+s for s in readouts if p+s in refwords])
frozen=root/"fingerprint_forecast.json"
if mode=="design":
    assert reciprocal
    result["automorphisms"]=sum(all(perm[opp[i]]==opp[perm[i]] for i in range(6)) for perm in itertools.permutations(range(6)))
    forecasts=[]
    for g in "xy":
        for i,j in enumerate(opp):
            if i>=j:
                continue
            c=classify(preps[i]+g)
            row=dict(g=g,anchor=i,partner=int(j),anchor_result=c)
            if "label" in c and c["margin"]>0:
                row["prediction"]=int(opp[c["label"]])
            forecasts.append(row)
    result["forecasts"]=forecasts
    out=frozen
else:
    design=json.loads(frozen.read_text())
    result["matches_relation"]=result["opposites"]==design["opposites"] and reciprocal
    rows=[]
    for row in design["forecasts"]:
        word=preps[row["partner"]]+row["g"]
        c=classify(word)
        rows.append(dict(word=word,prediction=row.get("prediction"),measured=c,
                         overlap_design_words=[word+s for s in readouts if word+s in design["used"]],
                         hit=bool("prediction" in row and c.get("label")==row["prediction"] and c["margin"]>0)))
    result["test"]=rows
    out=root/"fingerprint_result.json"
result["used"]=used
print({k:v for k,v in result.items() if k not in ("used","reference")})
out.write_text(json.dumps(result,indent=2)+"\n")
