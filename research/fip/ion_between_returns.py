"""FIP-51: score three readouts on common preparations and operations."""
import hashlib
import json
import sys
from pathlib import Path
from statistics import median
from fractions import Fraction
from scipy.stats import beta
from ion_readout_transfer import read

root=Path(__file__).resolve().parent
runs=sorted(json.loads((root/"ion_readout_transfer.json").read_text())["rows"],key=lambda r:r["file"])[1:]
suffixes=["y","yyy",""]
def nominal(w):
    x,y,z=0,0,1
    for g in w:
        if g=="x":
            y,z=-z,y
        else:
            assert g=="y"
            x,z=z,-x
    return (1+z)/2
def change(t):
    return Fraction(*t["after"])-Fraction(*t["before"])
def interval(k,n,tail):
    return [float(beta.ppf(tail,k,n-k+1)) if k else 0.,float(beta.ppf(1-tail,k+1,n-k)) if k<n else 1.]

rows=[]
for run in runs:
    path=Path(sys.argv[1])/run["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==run["sha256"]
    counts=read(path,71)
    for prep in ["xx","xxx","yyy"]:
        for n in range(3,66):
            row=dict(file=path.name,prep=prep,n=n,tests={},missing=[])
            rows.append(row)
            for s in suffixes:
                a,b=prep+"x"*n+s,prep+s
                if a not in counts or b not in counts:
                    row["missing"].extend(w for w in (a,b) if w not in counts)
                    continue
                t=dict(a=a,b=b,after=counts[a],before=counts[b])
                t["delta"]=float(change(t))
                row["tests"][s]=t
            row["diagnostic"]=n%4!=0 and abs(nominal(prep+"x"*n)-nominal(prep))>=.25
matched=[r for r in rows if not r["missing"]]
primary=[r for r in matched if r["diagnostic"]]
def summarize(rs):
    return dict(n=len(rs),equal_shots=sum(len({(v["after"][1],v["before"][1]) for v in r["tests"].values()})==1 for r in rs),
                median_abs={s:median(abs(r["tests"][s]["delta"]) for r in rs) for s in suffixes},
                joint_point={s:sum(abs(change(r["tests"][s]))<=Fraction(1,20) and abs(change(r["tests"][""]))>=Fraction(1,4) for r in rs) for s in suffixes[:2]}) if rs else dict(n=0)
unique={(r["file"],t[key]) for r in primary for t in r["tests"].values() for key in ("a","b")}
for r in primary:
    for t in r["tests"].values():
        a,b=[interval(*t[key],.05/(2*len(unique))) for key in ("after","before")]
        t["ci"]=[a[0]-b[1],a[1]-b[0]]
summary=dict(planned=len(rows),matched=len(matched),diagnostic_planned=sum(r["diagnostic"] for r in rows),
             primary=summarize(primary),original=summarize([r for r in matched if r["n"] in (16,32,64)]),unique=len(unique))
if primary:
    for s in suffixes:
        cis=[r["tests"][s]["ci"] for r in primary]
        summary["primary"].setdefault("median_width",{})[s]=median(b-a for a,b in cis)
        if s:
            summary["primary"].setdefault("joint_certificates",{})[s]=sum(
                r["tests"][s]["ci"][0]>=-.05 and r["tests"][s]["ci"][1]<=.05 and
                (r["tests"][""]["ci"][0]>.25 or r["tests"][""]["ci"][1]<-.25) for r in primary)
print(summary)
(root/"ion_between_returns.json").write_text(json.dumps(dict(summary=summary,rows=rows),indent=2)+"\n")
