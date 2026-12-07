"""Quadrature proxy from four pulse words, with all doubling controls."""
import cmath
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
from ion_readout_transfer import read

root = Path(__file__).parent
files = {}
for ref in json.loads((root / "ion_readout_transfer.json").read_text())["rows"]:
    path = Path(sys.argv[1]) / ref["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ref["sha256"]
    counts = read(path, sys.maxsize)
    blocks = {}
    directions = {}
    for n in (0, 128, 256, 512):
        words = ["x"*(n+j) for j in range(4)]
        block = dict(missing_lengths=[len(w) for w in words if w not in counts],
                     terminal_y={s:"x"*n+s in counts for s in ("y","yyy")})
        blocks[n] = block
        if block["missing_lengths"]:
            continue
        block["counts"] = [counts[w] for w in words]
        p = [k/t for k,t in block["counts"]]
        z = complex(p[0]-p[2], p[3]-p[1])
        block.update(real=z.real, imag=z.imag, radius=abs(z))
        if abs(z)==0:
            continue
        if n==0:
            baseline=z/abs(z)
        direction=z/abs(z)/baseline
        directions[n]=direction
        block["relative_deg"]=math.degrees(cmath.phase(direction))
        if n in (256,512) and n//2 in directions:
            pred=directions[n//2]**2
            block.update(doubling_deg=math.degrees(cmath.phase(pred)),
                         doubling_error=abs(direction-pred), nominal_error=abs(direction-1))
    if path.name.startswith("2015_02_09"):
        # Exploratory finite-count sensitivity, after evaluating the frozen comparisons.
        rng = np.random.default_rng(9001)
        draws = {}
        for n, block in blocks.items():
            samples = [rng.beta(k+.5, t-k+.5, size=20000) for k,t in block["counts"]]
            z = samples[0]-samples[2]+1j*(samples[3]-samples[1])
            draws[n] = z/abs(z)
        dirs = {n:z/draws[0] for n,z in draws.items()}
        for n in (256,512):
            diff = abs(dirs[n]-dirs[n//2]**2)-abs(dirs[n]-1)
            blocks[n]["count_gap_quantiles"] = np.quantile(diff,[.025,.5,.975]).tolist()
    files[path.name] = blocks
print(json.dumps(files, indent=2))
