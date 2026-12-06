"""Chronological four-word GST witness; argument is the original Zenodo ZIP."""
import hashlib
import json
from pathlib import Path
import sys
import zipfile
import numpy as np

root=Path(__file__).resolve().parent
archive=Path(sys.argv[1])
with archive.open("rb") as f:
    assert hashlib.file_digest(f,"md5").hexdigest()=="ee8d28b70563f008abada3397717f75c"
with archive.open("rb") as f:
    sha=hashlib.file_digest(f,"sha256").hexdigest()
labels=["{}","GxGx","Gy","GxGxGy"]
aliases={"(Gx)^2":"GxGx","(Gx)^2Gy":"GxGxGy"}
def parse(raw):
    records={}
    for section in raw.decode().strip().split("\n\n"):
        lines=[l.strip() for l in section.splitlines() if l.strip() and not l.startswith("#")]
        if not lines:
            continue
        label=aliases.get(lines[0],lines[0])
        if label not in labels:
            continue
        assert label not in records
        fields={k:v.split() for k,v in (line.split(":",1) for line in lines[1:])}
        t=np.array(fields["times"],dtype=float)
        outcome=np.array(fields["outcomes"],dtype=int)
        reps=np.array(fields["repetitions"],dtype=int)
        assert len(t)==len(outcome)==len(reps) and np.all(np.diff(t)>=0) and set(outcome)<={0,1} and np.all(reps>0)
        ts,idx=np.unique(t,return_inverse=True)
        total=np.bincount(idx,weights=reps).astype(int)
        zero=np.bincount(idx,weights=reps*(outcome==0)).astype(int)
        records[label]=dict(time=ts.tolist(),k=zero.tolist(),n=total.tolist())
    return records

def audit(raw):
    rec=parse(raw)
    r=dict(missing=sorted(set(labels)-rec.keys()),raw=rec)
    if r["missing"]:
        return r
    ts=[a["time"] for a in rec.values()]
    if len(set(map(len,ts)))>1:
        r["alignment"]="different numbers of timestamps"
        return r
    times=np.array(ts)
    if not np.all(times[:,:-1].max(axis=0)<times[:,1:].min(axis=0)):
        r["alignment"]="overlapping pass windows"
        return r
    def changes(ix):
        p={w:np.array(v["k"])[ix].sum()/np.array(v["n"])[ix].sum() for w,v in rec.items()}
        return [p["GxGxGy"]-p["Gy"],p["GxGx"]-p["{}"]]
    all_ix=np.arange(times.shape[1])
    blocks=np.array_split(all_ix,8)
    block=np.array([changes(ix) for ix in blocks])
    leave=np.array([changes(np.setdiff1d(all_ix,ix)) for ix in blocks])
    r.update(alignment="disjoint ordered pass windows",passes=len(all_ix),block_sizes=[len(ix) for ix in blocks],
             max_within_pass_span=float(np.ptp(times,axis=0).max()),elapsed=float(times.max()-times.min()),
             full=changes(all_ix),blocks=block.tolist(),leave_range=[leave.min(axis=0).tolist(),leave.max(axis=0).tolist()],
             joint_blocks=int(((abs(block[:,0])<=.05+1e-14)&(abs(block[:,1])>=.25)).sum()))
    return r
with zipfile.ZipFile(archive) as z:
    results={}
    for suffix in ["/gst/experiment/data/1/all_circuits/data/dataset.txt","/gst/experiment/data/2/data/dataset.txt"]:
        name,=[n for n in z.namelist() if n.endswith(suffix)]
        results[name]=audit(z.read(name))
for name,r in results.items():
    print(name,{k:v for k,v in r.items() if k!="raw"})
(root/"chronological_witness.json").write_text(json.dumps(dict(sha256=sha,doi="10.5281/zenodo.4033077",runs=results),indent=2)+"\n")
