"""FIP-38: design from circuit labels, then score the frozen design separately."""
import hashlib
import json
import sys
from pathlib import Path
from ion_readout_transfer import cal, predict, read, short_word

root = Path(__file__).resolve().parent
prior = json.loads((root/"ion_readout_transfer.json").read_text())
paths = [Path(sys.argv[2])/r["file"] for r in prior["rows"]]
for path, row in zip(paths, prior["rows"]):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
extended = "--extended" in sys.argv[3:]
max_length = 12 if extended else 6
stem = "long_paired_readout" if extended else "paired_readout"
forecast_path = root/f"{stem}_forecast.json"

def design():
    words = None
    for path in paths:
        labels = {short_word(line.split()[0], max_length) for line in path.read_text().splitlines()
                  if line.strip() and not line.startswith("#")}
        words = labels if words is None else words & labels
    words.discard(None)
    words -= set(cal) | set().union(*(set(row["counts"]) for row in prior["rows"]))
    groups = {}
    invalid = []
    for a in sorted(words):
        for i in range(1,len(a)-2):
            prefix, suffix = a[:i],a[i+2:]
            b = prefix+"yx"+suffix
            if a[i:i+2]=="xy" and b in words:
                if extended and not all(0 <= predict(w) <= 1 for w in (a,b)):
                    invalid.append([a,b])
                    continue
                groups.setdefault(prefix,[]).append(dict(suffix=suffix,a=a,b=b,forecast=abs(predict(a)-predict(b))))
    candidates=[]
    for prefix, rows in groups.items():
        low=min(rows,key=lambda r:(r["forecast"],len(r["suffix"]),r["suffix"]))
        high=min(rows,key=lambda r:(-r["forecast"],len(r["suffix"]),r["suffix"]))
        if low["forecast"]<=.05 and high["forecast"]>=.25:
            candidates.append(dict(prefix=prefix,low=low,high=high,gap=high["forecast"]-low["forecast"]))
    choice=min(candidates,key=lambda r:(-r["gap"],len(r["prefix"]),r["prefix"])) if candidates else None
    forecast_path.write_text(json.dumps(dict(menu=groups,choice=choice,**({"invalid":invalid} if extended else {})),indent=2)+"\n")
    print(choice)

def score():
    from scipy.stats import beta
    def interval(k,n):
        return (float(beta.ppf(.0125,k,n-k+1)) if k else 0.,
                float(beta.ppf(.9875,k+1,n-k)) if k<n else 1.)
    choice=json.loads(forecast_path.read_text())["choice"]
    if "--geometry" in sys.argv[3:]:
        choice = {"low":{"a":"xxyx","b":"xyxx"}, "high":{"a":"xxyyxx","b":"xyxyxx"}}
    if choice is None:
        raise SystemExit("No eligible contrast pair; scoring unavailable.")
    result=[]
    for path in paths:
        counts=read(path,max_length)
        row=dict(file=path.name)
        for key in ["low","high"]:
            a,b=(counts[choice[key][w]] for w in ("a","b"))
            difference=a[0]/a[1]-b[0]/b[1]
            la,ua=interval(*a)
            lb,ub=interval(*b)
            row[key]=dict(a=a,b=b,difference=difference,ci=[la-ub,ua-lb])
        result.append(row)
        print(path.name,*(round(abs(row[k]["difference"]),4) for k in ("low","high")),row["low"]["ci"])
    output = "geometry_readout_result.json" if "--geometry" in sys.argv[3:] else f"{stem}_result.json"
    (root/output).write_text(json.dumps(result,indent=2)+"\n")

if sys.argv[1]=="design":
    design()
elif sys.argv[1]=="score":
    score()
else:
    raise SystemExit("use design or score and a source directory")
