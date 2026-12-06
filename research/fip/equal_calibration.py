"""FIP-34. Supply the hash-verified Zenodo 5146074 zip on the command line."""
import argparse
import hashlib
import json
import re
import zipfile
from pathlib import Path
from statistics import mean
import numpy as np

def distance(a, b):
    previous = list(range(len(b)+1))
    for i, x in enumerate(a, 1):
        row = [i]
        for j, y in enumerate(b, 1):
            row.append(min(row[-1]+1, previous[j]+1, previous[j-1]+(x!=y)))
        previous = row
    return previous[-1]

def rmse(rows, method):
    return mean((r[method]-r["observed"])**2 for r in rows)**0.5

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("archive", type=Path)
archive = parser.parse_args().archive
root = Path(__file__).resolve().parent
receipt = json.loads((root/"gst_structure_audit.json").read_text())
assert hashlib.sha256(archive.read_bytes()).hexdigest() == receipt["archive_sha256"]
with zipfile.ZipFile(archive) as z:
    header, *lines = z.read(receipt["member"]).decode().splitlines()
delays = list(map(int,re.findall(r'delay_(\d+) 0 count',header)))
first = delays.index(min(delays))
counts = {}
for line in lines:
    if not line.strip() or line.startswith("#"):
        continue
    label,*values = line.split()
    word = tuple(re.findall(r"G[xyi]",label))
    assert "".join(word)==re.sub(r"[(){}]","",label)
    values=np.asarray(values,dtype=int).reshape(len(delays),2)
    if word in counts:
        assert np.array_equal(counts[word],values)
    counts[word]=values
fid=[(),("Gx",),("Gy",),("Gx","Gx")]
gates=[("Gi",),("Gx",),("Gy",)]
train={a+g+b for a in fid for b in fid for g in [(),*gates]}
cal={w:counts[w][first,0]/counts[w][first].sum() for w in train}
matrix=lambda g: np.array([[cal[a+g+b] for a in fid] for b in fid])
base=matrix(())
operators={g[0]:matrix(g)@np.linalg.inv(base) for g in gates}
predictions={}
rows=[]
for w in sorted(set(counts)-train):
    v=base[:,0]
    for g in w:
        v=operators[g]@v
    ds={a:distance(w,a) for a in train}
    donors=sorted(a for a,d in ds.items() if d==min(ds.values()))
    model=dict(composition=float(v[0]),neighbors=mean(cal[a] for a in donors),constant=mean(cal.values()))
    name="".join(w)
    predictions[name]=dict(**model,donors=["".join(d) for d in donors])
    for i,d in enumerate(delays):
        if i!=first:
            rows.append(dict(word=name,delay=d,**model,observed=counts[w][i,0]/counts[w][i].sum()))
methods=("composition","neighbors","constant")
assert len(train)==40 and len(predictions)==52 and len(rows)==52*38
old=next(r for r in receipt["rows"] if r["delay"]==min(delays))
assert all(abs(predictions[p["sequence"]]["composition"]-p["predicted"])<1e-10 for p in old["predictions"])
pairs=sorted({(p["a"],p["b"]) for p in json.loads((root/"adjacent_swaps.json").read_text())["records"]})
table={(r["word"],r["delay"]):r for r in rows}
contrasts=[dict(a=a,b=b,delay=d,**{k:table[a,d][k]-table[b,d][k] for k in (*methods,"observed")}) for a,b in pairs for d in delays if d!=min(delays)]
groups=[[r for r in rows if r["word"]==w] for w in predictions]
summary=dict(primary={k:rmse(rows,k) for k in methods},contrast={k:rmse(contrasts,k) for k in methods},
             word_wins=sum(bool(rmse(g,"composition")<rmse(g,"neighbors")) for g in groups),
             invalid={k:sum(not 0<=p[k]<=1 for p in predictions.values()) for k in methods})
print(summary)
(root/"equal_calibration.json").write_text(json.dumps(dict(summary=summary,predictions=predictions,rows=rows,contrasts=contrasts),indent=2)+"\n")
