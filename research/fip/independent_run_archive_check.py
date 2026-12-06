"""Partial, retrospective FIP-41 test. Supply the FIP-37 data directory."""
import hashlib
import json
import sys
from pathlib import Path
from scipy.stats import beta
from ion_readout_transfer import read

root=Path(__file__).resolve().parent
design=json.loads((root/"independent_run_design.json").read_text())
runs=json.loads((root/"ion_readout_transfer.json").read_text())["rows"]
rows=[]
for item in runs:
    path=Path(sys.argv[1])/item["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==item["sha256"]
    counts=read(path)
    for name in ("low","high"):
        words=[design[name][k] for k in ("a","b")]
        available={w:counts[w] for w in words if w in counts}
        row=dict(file=path.name,pair=name,counts=available,missing=[w for w in words if w not in counts])
        if not row["missing"]:
            intervals=[]
            for w in words:
                k,n=counts[w]
                intervals.append((float(beta.ppf(.0125,k,n-k+1)) if k else 0.,
                                  float(beta.ppf(.9875,k+1,n-k)) if k<n else 1.))
            row["difference"]=sum(sign*counts[w][0]/counts[w][1] for sign,w in zip((1,-1),words))
            row["interval"]=[intervals[0][0]-intervals[1][1],intervals[0][1]-intervals[1][0]]
            print(row)
        rows.append(row)
(root/"independent_run_archive_check.json").write_text(json.dumps(rows,indent=2)+"\n")
