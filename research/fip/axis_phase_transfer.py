"""Cross-axis contrasts using shared word-level finite-count draws."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from ion_readout_transfer import read

root = Path(__file__).parent
rng = np.random.default_rng(9201)


def analyze(counts):
    cache = {}

    def prob(word):
        if word not in cache:
            k, t = counts[word]
            cache[word] = np.r_[k/t, rng.beta(k+.5, t-k+.5, 20000)]
        return cache[word]

    phases = {}
    blocks = {}
    for axis in "xy":
        for n in (0,128,256,512):
            words = [axis*(n+i) for i in range(4)]
            block = dict(missing=[len(w) for w in words if w not in counts])
            blocks[f"{axis}{n}"] = block
            if block["missing"]:
                continue
            a,b,c,d = map(prob,words)
            z = (a-c)+1j*(d-b)
            block["radius"] = abs(z[0])
            if abs(z[0]) == 0:
                continue
            if n==0:
                phases[axis,0] = z/abs(z)
            elif (axis,0) in phases:
                phase = (z/abs(z))/phases[axis,0]
                phases[axis,n] = phase
                block["relative_deg"] = np.angle(phase[0],deg=True)
    tests = []
    for n in (128,256,512):
        if not all((a,n) in phases for a in "xy"):
            continue
        x,y = phases["x",n], phases["y",n]
        ratio = y/x
        point = np.angle(ratio[0],deg=True)
        local = point+np.angle(ratio[1:]/ratio[0],deg=True)
        gap = abs(y-x)-abs(y-1)
        tests.append(dict(n=n, y_minus_x_deg=point,
                          interval=np.quantile(local,[.025,.975]).tolist(),
                          transfer_error=abs(y[0]-x[0]), nominal_error=abs(y[0]-1),
                          error_gap_interval=np.quantile(gap[1:],[.025,.975]).tolist()))
    return dict(blocks=blocks, tests=tests)


files = {}
for ref in json.loads((root/"ion_readout_transfer.json").read_text())["rows"]:
    path = Path(sys.argv[1])/ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref["sha256"]
    files[path.name] = analyze(read(path,515))
scored = [f["tests"] for f in files.values() if f["tests"]]
means = {key:np.mean([np.mean([t[key] for t in tests]) for tests in scored])
         for key in ("transfer_error","nominal_error")} if scored else {}
print(json.dumps(dict(files=files,equal_file_means=means),indent=2,allow_nan=False))
