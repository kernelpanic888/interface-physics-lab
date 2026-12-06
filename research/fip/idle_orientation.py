"""Design and score the run-1 to run-2 idle-word orientation transfer."""
from itertools import combinations, product
from pathlib import Path
import hashlib
import json
import re
import sys
import zipfile

import numpy as np
from scipy.stats import beta
from ion_readout_transfer import short_word

root = Path(__file__).parent
mode, path = sys.argv[1:]
assert mode in ("design", "score")
def load(name):
    return json.loads((root/name).read_text())

cal = load("fingerprint_forecast.json")
preps = cal["preps"]
reads = ("", "x", "y")
def keys(group, s):
    return [[p+s+r for r in reads] for p in group]

def det(a):
    return np.linalg.det(a[...,1:,:]-a[...,:1,:])

def matrix(group, suffix, counts):
    return np.array([[counts[w][0]/counts[w][1] for w in row] for row in keys(group,suffix)])

groups = list(combinations(preps, 4))
volumes = [float(det(matrix(g,"",cal["used"]))) for g in groups]
selected = [groups[np.argmax(np.abs(volumes))], groups[np.argmin(np.abs(volumes))]]
design_file = "idle_orientation_design.json"
wanted = set()
if mode == "score":
    design = load(design_file)
    wanted = {w for g in design for s in g["suffixes"] for row in keys(g["preps"],s) for w in row}
with open(path,"rb") as stream:
    assert hashlib.file_digest(stream, "md5").hexdigest()=="ee8d28b70563f008abada3397717f75c"
names = set()
counts = {}
with zipfile.ZipFile(path) as archive:
    member, = [n for n in archive.namelist() if n.endswith("/gst/experiment/data/2/data/dataset.txt")]
    with archive.open(member) as stream:
        word = None
        for line in stream:
            t = line.decode().strip()
            if not t or t.startswith("#"):
                continue
            if ":" not in t:
                word = short_word(re.sub(r"\(((?:G[ixy])+)\)(?!\^)",r"\1",t),254)
                if word is not None:
                    names.add(word)
            elif word in wanted:
                if t.startswith("outcomes:"):
                    out = np.fromstring(t.partition(":")[2],sep=" ",dtype=int)
                elif t.startswith("repetitions:"):
                    rep = np.fromstring(t.partition(":")[2],sep=" ",dtype=int)
                    assert len(rep)==len(out) and np.all(rep>0) and set(out)<= {0,1}
                    value = [int(rep[out==0].sum()),int(rep.sum())]
                    assert counts.setdefault(word,value)==value
if mode == "design":
    design = []
    for group in selected:
        p = group[0]
        candidates = {w[len(p):] for w in names if w.startswith(p)}
        suffixes = sorted((s for s in candidates if "i" in s and len(s)<=250
                           and all(w in names for row in keys(group,s) for w in row)),key=lambda s:(len(s),s))
        design.append(dict(preps=group, calibration=volumes[groups.index(group)], suffixes=suffixes))
    output, result = design_file, design
else:
    assert set(counts)==wanted
    cal_words = {p+r for p in preps for r in reads}
    tail = .025/(len(cal_words)+len(wanted))
    corners = np.array(list(product([0,1],repeat=12)),dtype=bool).reshape(-1,4,3)
    def interval(w, source):
        k,n = source[w]
        return [beta.ppf(tail,k,n-k+1) if k else 0, beta.isf(tail,k+1,n-k) if k<n else 1]
    def measure(group,s,source):
        box = np.array([[interval(w,source) for w in row] for row in keys(group,s)])
        values = det(np.where(corners,box[:,:,1],box[:,:,0]))
        return dict(point=float(det(matrix(group,s,source))),low=float(values.min()),high=float(values.max()))
    rows = []
    for g in design:
        p = g["preps"]
        rows.append(dict(preps=p,calibration=measure(p,"",cal["used"]),
                         endpoints=[dict(suffix=s,**measure(p,s,counts)) for s in g["suffixes"]]))
    result = dict(groups=rows, counts=counts, calibration_words=len(cal_words),
                  overlap=sorted(wanted.intersection(load("empirical_composition_result.json")["counts"])))
    output = "idle_orientation_result.json"
(root/output).write_text(json.dumps(result,indent=2)+"\n")
