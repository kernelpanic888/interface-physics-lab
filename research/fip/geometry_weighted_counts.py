"""Measure the design locked from shot budgets, without retuning."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
from geometry_weighted import design
from geometry_menu import probability
from ion_readout_transfer import read

root=Path(__file__).parent
plans=json.loads((root/'geometry_weighted.json').read_text())['files']
out={}
for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
    path=Path(sys.argv[1])/ref['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
    c=read(path,34)
    def p(w):
        a,b=c[w]
        return a/b
    plan=plans[path.name]
    weights=plan['weights']
    np.testing.assert_allclose(sum(v*np.array(design(w)) for w,v in weights.items()),[0]*8+[1],atol=1e-10)
    observed=sum(v*p(w) for w,v in weights.items())
    widths={k:math.sqrt(.5*math.log(240)*v) for k,v in plan['variances'].items()}
    width=widths['pooled']
    gain=p('')-(p('xx')+p('yy'))/2
    modeled=[gain*sum(v*probability(w,0,np.radians(d)) for w,v in weights.items()) for d in (-.3,.3)]
    out[path.name]=dict(observed=observed,interval=[observed-width,observed+width],widths=widths,modeled=modeled)
print(json.dumps(out,indent=2))
