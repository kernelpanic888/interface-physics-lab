"""Score only the locked unequal-duration exploratory pair."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from geometry_menu import probability
from ion_readout_transfer import read

root=Path(__file__).parent
a,b=json.loads((root/'geometry_menu.json').read_text())['unequal']['words']
def contrast(ex,ey):
    ops={g:Rotation.from_euler(g,np.pi/2+e).as_matrix() for g,e in zip('xy',(ex,ey))}
    signals=[]
    for w in (a,b):
        v=np.array([0.,0.,1.])
        for g in w:
            v=ops[g] @ v
        signals.append(v[2]/2)
    return signals[0]-signals[1]
h=1e-6
slope=[(contrast(h,0)-contrast(-h,0))/(2*h),(contrast(0,h)-contrast(0,-h))/(2*h)]
out={}
for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
    path=Path(sys.argv[1])/ref['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
    c=read(path,34)
    def p(w):
        k,t=c[w]
        return k/t
    scale=p('')-(p('xx')+p('yy'))/2
    measured=p(a)-p(b)
    width=math.sqrt(.5*(1/c[a][1]+1/c[b][1])*math.log(2*6/.05))
    out[path.name]=dict(counts=[c[a],c[b]],observed=measured,interval=[measured-width,measured+width],
                        modeled=[scale*(probability(a,0,d)-probability(b,0,d)) for d in np.radians([-.3,.3])])
print(json.dumps(dict(lengths=[len(a),len(b)],axis_error_slopes=slope,files=out),indent=2))
