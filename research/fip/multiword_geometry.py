"""Find an exact nuisance-cancelling contrast using only shared word labels."""
import json
import sys
from pathlib import Path
import numpy as np
from geometry_menu import probability, shared_menu

x=np.array([[1,0,0],[0,0,-1],[0,1,0]])
y=np.array([[0,0,1],[0,1,0],[-1,0,0]])
jx=np.array([[0,0,0],[0,0,-1],[0,1,0]])
jy=np.array([[0,0,1],[0,0,0],[-1,0,0]])
jz=np.array([[0,-1,0],[1,0,0],[0,0,0]])
zero=np.zeros((3,3),dtype=int)


def features(word):
    state=np.array([0,0,1])
    slopes=np.zeros((3,3),dtype=int)
    for gate in word:
        rot,der=(x,[jx@x,zero,zero]) if gate=='x' else (y,[zero,jy@y,jz@y-y@jz])
        slopes=slopes@rot.T+np.array(der)@state
        state=rot@state
    return [1,(1+state[2])/2,*list(slopes[:,2]/2)]


def select(directory):
    menu=shared_menu(directory)
    ranks={}
    best=None
    for length in sorted(set(map(len,menu))):
        words=sorted(w for w in menu if len(w)==length)
        features_matrix=np.array([features(w) for w in words])
        nuisance,tilt=features_matrix[:,:4],features_matrix[:,4]
        residual=tilt-nuisance@np.linalg.lstsq(nuisance,tilt,rcond=None)[0]
        norm=float(np.linalg.norm(residual))
        ranks[length]=dict(words=len(words),rank=int(np.linalg.matrix_rank(nuisance)),
                           full_rank=int(np.linalg.matrix_rank(features_matrix)),norm=norm)
        if norm>1e-10 and (best is None or norm>best['norm']+1e-10):
            weights=residual/norm**2
            weights[abs(weights)<1e-12]=0
            np.testing.assert_allclose(weights@features_matrix,[0,0,0,0,1],atol=1e-10)
            best=dict(length=length,norm=norm,weights={w:float(v) for w,v in zip(words,weights) if v})
    return dict(ranks=ranks,best=best)


if __name__=='__main__':
    print(json.dumps(select(Path(sys.argv[1])),indent=2))
