"""Score all archive contexts for XY versus YX. Argument: Zenodo 5146074 zip."""
import hashlib
import json
import re
import sys
import zipfile
from pathlib import Path
from statistics import mean

def nominal(word):
    x,y,z = 0,0,1
    for gate in word:
        if gate == "x":
            y,z = -z,y
        elif gate == "y":
            x,z = z,-x
        else:
            assert gate == "i"
    return (1+z)/2

root=Path(__file__).resolve().parent
archive=Path(sys.argv[1])
digest=hashlib.sha256(archive.read_bytes()).hexdigest()
assert digest=="e3735bfc0d279f4bb9c477297610e686f098f64dc20c6c80b6c0b86d3414e794"
with zipfile.ZipFile(archive) as source:
    member, = [name for name in source.namelist() if name.endswith("no_Iz.txt")]
    header,*lines=source.read(member).decode().splitlines()
delays=list(map(int,re.findall(r"delay_(\d+) 0 count",header)))
assert len(delays)==len(set(delays))==39
records={}
for line in lines:
    if not line.strip() or line.startswith("#"):
        continue
    label,*raw=line.split()
    word="".join(re.findall(r"G([ixy])",label))
    assert re.sub(r"[(){}]","",label)=="".join("G"+g for g in word)
    counts=list(map(int,raw))
    assert len(counts)==2*len(delays) and min(counts)>=0
    probs=[a/(a+b) for a,b in zip(counts[::2],counts[1::2])]
    assert records.get(word,probs)==probs
    records[word]=probs

contexts=[]
for a in sorted(records):
    for i in range(len(a)-1):
        if a[i:i+2]!="xy":
            continue
        pre,post=a[:i],a[i+2:]
        b=pre+"yx"+post
        if b in records:
            observed=[v-w for v,w in zip(records[a],records[b])]
            contexts.append(dict(pre=pre,post=post,first=a,second=b,ideal=nominal(a)-nominal(b),observed=observed))
witness=min(contexts,key=lambda c:(-abs(c["ideal"]),len(c["pre"]+c["post"]),c["pre"],c["post"]))
empty,=[c for c in contexts if not(c["pre"] or c["post"])]
summary={}
for name,nonzero in [("zero",False),("nonzero",True)]:
    group=[c for c in contexts if bool(c["ideal"])==nonzero]
    values=[v for c in group for v in c["observed"]]
    summary[name]=dict(contexts=len(group),cells=len(values),rms=mean(v*v for v in values)**.5,
                       within=sum(abs(v)<=.05 for v in values),sign_hits=sum(v*c["ideal"]>0 for c in group for v in c["observed"]))
for name,c in [("empty",empty),("witness",witness)]:
    summary[name]=dict(first=c["first"],second=c["second"],ideal=c["ideal"],mean=mean(c["observed"]),low=min(c["observed"]),high=max(c["observed"]))
print(summary)
(root/"order_context.json").write_text(json.dumps(dict(sha256=digest,member=member,delays=delays,summary=summary,contexts=contexts),indent=2)+"\n")
