"""Prospective four-cell contrast for model discrimination."""
import json
import math
import numpy as np
from scipy.spatial.transform import Rotation
from finite_pulse_timing import profile


def probability(shape,tau,delta,n):
    visibility=.8
    delay=.35
    if shape=='command':
        return (1-visibility*np.sin(delta*(delay+tau)))/2
    drive,dt=profile(tau,shape,n)
    state=np.array([0.,0.,1.])
    for omega in drive:
        state=Rotation.from_rotvec([omega*dt,0,delta*dt]).apply(state)
    state=Rotation.from_rotvec([0,0,delta*delay]).apply(state)
    for omega in drive:
        state=Rotation.from_rotvec([0,omega*dt,delta*dt]).apply(state)
    return (1+visibility*state[2])/2


def run():
    models=[]
    for shape in ['command','gaussian','rectangle']:
        cells=[float(probability(shape,t,d,2000)) for t in [.025,.10] for d in [-.5,.5]]
        control=[probability(shape,t,d,1000) for t in [.025,.10] for d in [-.5,.5]]
        assert np.max(np.abs(np.array(cells)-control))<1e-7
        contrast=cells[2]-cells[3]-cells[0]+cells[1]
        models.append(dict(shape=shape,probabilities=cells,contrast=contrast))
    ordered=sorted(m['contrast'] for m in models)
    gaps=np.diff(ordered)
    margin=float(min(gaps)/2)
    counts=math.ceil(2*math.log(40)/margin**2)
    reserved=math.ceil(2*math.log(40)/(margin/2)**2)
    return dict(models=models,midpoints=[float((a+b)/2) for a,b in zip(ordered,ordered[1:])],
                half_gap=margin,shots_per_cell=counts,total=4*counts,
                systematic_margin=margin/2,shots_per_cell_with_reserve=reserved,total_with_reserve=4*reserved)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
