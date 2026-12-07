"""Archived response and difference diagnostic for the two locked designs."""
import hashlib
import json
import math
import sys
from pathlib import Path
from ion_readout_transfer import read

root=Path(__file__).parent
probes=json.loads((root/'disjoint_allocation.json').read_text())['probes']
files={}
for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
    path=Path(sys.argv[1])/ref['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
    counts=read(path,34)
    contrasts=[]
    variances=[]
    for probe in probes:
        weights=probe['weights']
        value=sum(v*counts[w][0]/counts[w][1] for w,v in weights.items())
        var=sum(v*v/counts[w][1] for w,v in weights.items())
        contrasts.append(value)
        variances.append(var)
    gap=contrasts[0]-contrasts[1]
    radius=math.sqrt(.5*math.log(240)*sum(variances))
    files[path.name]=dict(contrasts=contrasts,gap=gap,interval=[gap-radius,gap+radius])
print(json.dumps(files,indent=2))
