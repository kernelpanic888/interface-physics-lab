"""Score the frozen common geometry contrast in measured probability units."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
from geometry_menu import probability
from ion_readout_transfer import read

root=Path(__file__).parent
best=json.loads((root/'multiword_geometry.json').read_text())['best']
weights=best['weights']
def signal(e,d):
    return sum(v*probability(w,e,d) for w,v in weights.items())

h=1e-6
assert abs(signal(0,0))<1e-12
assert abs((signal(0,h)-signal(0,-h))/(2*h)-1)<1e-8
assert abs((signal(h,0)-signal(-h,0))/(2*h))<1e-8
files={}
for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
    path=Path(sys.argv[1])/ref['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
    counts=read(path,34)
    def p(w):
        a,b=counts[w]
        return a/b
    scale=p('')-(p('xx')+p('yy'))/2
    measured=sum(v*p(w) for w,v in weights.items())
    width=math.sqrt(.5*math.log(2*6/.05)*sum(v*v/counts[w][1] for w,v in weights.items()))
    files[path.name]=dict(counts={w:counts[w] for w in weights},observed=measured,
                          interval=[measured-width,measured+width],gain=scale,
                          modeled=[scale*signal(0,np.radians(d)) for d in (-.3,.3)])
print(json.dumps(files,indent=2))
