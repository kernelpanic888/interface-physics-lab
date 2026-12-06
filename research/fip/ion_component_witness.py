"""FIP-49. Score a fixed readout probability under X and control Y gates."""
import hashlib
import json
from collections import Counter
from pathlib import Path
import sys
from scipy.stats import beta
from ion_readout_transfer import read

root=Path(__file__).resolve().parent
archive=json.loads((root/"ion_readout_transfer.json").read_text())
def ideal(w):
    x,y,z=0,0,1
    for g in w:
        if g=="x":
            y,z=-z,y
        elif g=="y":
            x,z=z,-x
        else:
            raise ValueError(g)
    return (1+z)/2

def ci(pair,tail):
    k,n=pair
    return (float(beta.ppf(tail,k,n-k+1)) if k else 0.,
            float(beta.ppf(1-tail,k+1,n-k)) if k<n else 1.)
def bounds(row,tail):
    a,b=ci(row["after"],tail),ci(row["before"],tail)
    return [a[0]-b[1],a[1]-b[0]]
def classify(interval):
    lo,hi=interval
    if lo>=-.05 and hi<=.05:
        return "inside"
    if lo>.05 or hi<-.05:
        return "outside"
    return "unresolved"

records=[]
primary_words=set()
for r in archive["rows"]:
    path=Path(sys.argv[1])/r["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==r["sha256"]
    data=read(path,12)
    for prep in ("","x","xxx","xx","y","yyy"):
        for n in (1,2,4,8):
            for axis in "xy":
                baseline=prep+"y"
                word=prep+axis*n+"y"
                difference=abs(ideal(word)-ideal(baseline))
                if axis=="x":
                    assert difference==0
                row=dict(file=path.name,prep=prep,n=n,axis=axis,baseline=baseline,word=word,ideal_abs=difference)
                records.append(row)
                if baseline not in data or word not in data:
                    row["missing"]=[w for w in (baseline,word) if w not in data]
                    continue
                a,b=data[word],data[baseline]
                row.update(after=a,before=b,change=a[0]/a[1]-b[0]/b[1])
                if axis=="x":
                    primary_words.update([(path.name,word),(path.name,baseline)])
primary=[r for r in records if r["axis"]=="x" and "change" in r]
control=[r for r in records if r["axis"]=="y" and r["ideal_abs"]>=.25 and "change" in r]
for r in primary:
    for key,tail in [("point",.0125),("family",.05/(2*len(primary_words)))]:
        r[key]=bounds(r,tail)
        r[key+"_class"]=classify(r[key])
def within(r):
    # Compare exact integer cross-products at the inclusive engineering thresholds.
    (a,n),(b,m)=r["after"],r["before"]
    return 20*abs(a*m-b*n)<=m*n
def detected(r):
    (a,n),(b,m)=r["after"],r["before"]
    return 4*abs(a*m-b*n)>=m*n
summary=dict(primary=len(primary),unique_primary_probabilities=len(primary_words),
             within=sum(map(within,primary)),positive_control=len(control),detected=sum(map(detected,control)),
             planned_positive_controls=sum(r["axis"]=="y" and r["ideal_abs"]>=.25 for r in records),
             point=Counter(r["point_class"] for r in primary),family=Counter(r["family_class"] for r in primary))
print(summary)
for run in archive["rows"]:
    rs=[r for r in primary if r["file"]==run["file"]]
    print(run["file"],len(rs),sum(map(within,rs)),Counter(r["family_class"] for r in rs))
print([(r["file"][:10],r["prep"],r["n"],round(r["change"],4)) for r in primary if r["family_class"]!="unresolved"])
(root/"ion_component_witness.json").write_text(json.dumps(dict(summary=summary,records=records),indent=2)+"\n")
