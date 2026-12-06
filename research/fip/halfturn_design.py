"""Choose complete half-turn circuits using names, ignoring measurement columns."""
import hashlib
import json
import sys
from pathlib import Path
from ion_readout_transfer import short_word

root = Path(__file__).parent
def load(name):
    return json.loads((root/name).read_text())

preps = load("idle_orientation_design.json")[0]["preps"]
maps = load("empirical_composition_forecast.json")["maps"]
def action(word):
    labels = list(range(6))
    for gate in word:
        labels = [maps[gate][i] for i in labels]
    return labels

def keys(s):
    return [[p+s+r for r in ("","x","y")] for p in preps]

def main():
    rows = []
    for record in load("ion_readout_transfer.json")["rows"]:
        path = Path(sys.argv[1])/record["file"]
        assert hashlib.sha256(path.read_bytes()).hexdigest()==record["sha256"]
        names = {short_word(line.split()[0],132) for line in path.read_text().splitlines()
                 if line.strip() and not line.startswith("#")}
        candidates = sorted((w for w in names if w is not None and len(w)<=128 and "i" not in w
                             and all(k in names for row in keys(w) for k in row)),key=lambda w:(len(w),w))
        choices = {}
        for branch in ("","xx","yy","xxyy"):
            if branch in candidates:
                choices[branch] = branch
            else:
                choices[branch] = next((w for w in candidates if branch and action(w)==action(branch)),None)
        rows.append(dict(file=path.name,sha256=record["sha256"],choices=choices))
    print(json.dumps(rows,indent=2))
if __name__=="__main__":
    main()
