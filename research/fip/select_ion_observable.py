"""FIP-50 calibration-only selection, then separate later-run scoring."""
from pathlib import Path
import json
import hashlib
import sys
from fractions import Fraction
from scipy.stats import beta
from ion_readout_transfer import read

root=Path(__file__).resolve().parent
runs=sorted(json.loads((root/"ion_readout_transfer.json").read_text())["rows"],key=lambda r:r["file"])
frozen=root/"ion_observable_choice.json"
def load(row,length):
    p=Path(sys.argv[2])/row["file"]
    assert hashlib.sha256(p.read_bytes()).hexdigest()==row["sha256"]
    return read(p,length)
def compare(data,a,b):
    if a not in data or b not in data:
        return dict(a=a,b=b,missing=[w for w in (a,b) if w not in data])
    ka,na=data[a]
    kb,nb=data[b]
    return dict(a=a,b=b,after=[ka,na],before=[kb,nb],delta=float(Fraction(ka,na)-Fraction(kb,nb)))
def design():
    d=load(runs[0],6)
    table=[]
    for s in ["","x","y","xxx","yyy"]:
        xs=[compare(d,p+"x"*n+s,p+s) for p in ("","x","y") for n in (1,2)]
        ys={p:compare(d,p+"y"+s,p+s) for p in ("","x","y")}
        row=dict(suffix=s,x=xs,y=ys)
        if all("delta" in t for t in xs+list(ys.values())):
            best=min(ys,key=lambda p:(-abs(ys[p]["delta"]),len(p),p))
            if abs(ys[best]["delta"])>=.25:
                row.update(worst=max(abs(t["delta"]) for t in xs),control=best)
        table.append(row)
    w=min((r for r in table if "worst" in r),key=lambda r:(r["worst"],len(r["suffix"]),r["suffix"]))
    choice=dict(suffix=w["suffix"],control=w["control"],worst=w["worst"],table=table)
    frozen.write_text(json.dumps(choice,indent=2)+"\n")
    print([(r["suffix"],r.get("worst")) for r in table],w["control"])
def limits(counts,tail):
    k,n=counts
    return (beta.ppf(tail,k,n-k+1) if k else 0.,beta.ppf(1-tail,k+1,n-k) if k<n else 1.)
def score():
    choice=json.loads(frozen.read_text())
    s,p=choice["suffix"],choice["control"]
    rows=[]
    controls=[]
    for run in runs[1:]:
        data=load(run,70)
        controls.append(dict(file=run["file"],**compare(data,p+"y"+s,p+s)))
        for prep in ["xx","xxx","yyy"]:
            for n in (16,32,64):
                rows.append(dict(file=run["file"],prep=prep,n=n,**compare(data,prep+"x"*n+s,prep+s)))
    valid=[r for r in rows if "delta" in r]
    distinct={(r["file"],r[k]) for r in valid for k in ("a","b")}
    for r in valid:
        a,b=[limits(r[k],.05/(2*len(distinct))) for k in ("after","before")]
        lo,hi=a[0]-b[1],a[1]-b[0]
        r.update(interval=[lo,hi],status="inside" if lo>=-.05 and hi<=.05 else "outside" if lo>.05 or hi<-.05 else "unresolved")
    summary=dict(available=len(valid),within=sum(abs(r["delta"])<=.05 for r in valid),unique=len(distinct),
                 resolved=sum(r["status"]=="inside" for r in valid),violated=sum(r["status"]=="outside" for r in valid),
                 controls=[r.get("delta") for r in controls])
    print(summary)
    (root/"ion_observable_transfer.json").write_text(json.dumps(dict(summary=summary,rows=rows,controls=controls),indent=2)+"\n")
if sys.argv[1]=="design":
    design()
elif sys.argv[1]=="score":
    score()
