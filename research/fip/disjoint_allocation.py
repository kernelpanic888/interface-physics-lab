"""Plan two fixed geometry probes using no recorded measurement outcomes."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from geometry_weighted import design
from geometry_menu import probability, shared_menu


def plan(directory):
    menu=shared_menu(directory)
    options=[]
    for length in sorted(set(map(len,menu))):
        words=sorted(w for w in menu if len(w)==length)
        m=np.array([design(w) for w in words]).T
        rhs=np.r_[np.zeros(8),1.]
        fit=linprog(np.ones(2*len(words)),A_eq=np.column_stack((m,-m)),b_eq=rhs,
                    bounds=(0,None),method='highs')
        if fit.status==2:
            continue
        if not fit.success:
            raise RuntimeError(fit.message)
        w=fit.x[:len(words)]-fit.x[len(words):]
        np.testing.assert_allclose(m@w,rhs,atol=1e-9)
        options.append((sum(abs(w)),length,{s:v for s,v in zip(words,w) if abs(v)>1e-12}))
    options.sort(key=lambda t:(round(t[0],8),t[1]))
    probes=[]
    for norm,length,weights in options[:2]:
        signals=[.8*sum(v*probability(w,0,np.radians(t)) for w,v in weights.items())
                 for t in (-.3,.3)]
        target=min(map(abs,signals))
        factor=(np.sqrt(np.log(80))+np.sqrt(np.log(10)))**2/(2*target**2)
        shots={w:int(np.ceil(factor*norm*abs(v))) for w,v in weights.items()}
        variance=sum(v*v/shots[w] for w,v in weights.items())
        threshold=np.sqrt(.5*np.log(80)*variance)
        miss=np.exp(-2*(target-threshold)**2/variance)
        assert target>threshold and miss<=.1+1e-12
        probes.append(dict(length=length,l1=norm,weights=weights,shots=shots,total=sum(shots.values()),
                           signals=signals,variance_bound_factor=variance,threshold=threshold,miss_upper=miss))
    assert len(probes)==2 and not set(probes[0]['weights'])&set(probes[1]['weights'])
    return dict(feasible=[(length,norm) for norm,length,_ in options],probes=probes,
                difference_95_halfwidth=np.sqrt(.5*np.log(40)*sum(p['variance_bound_factor'] for p in probes)))


if __name__=='__main__':
    print(json.dumps(plan(Path(sys.argv[1])),indent=2))
