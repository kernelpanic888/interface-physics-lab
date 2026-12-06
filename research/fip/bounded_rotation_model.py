"""Contracted rotation model used for both hardware platforms."""
import numpy as np
from scipy.spatial.transform import Rotation

gates="ixy"
def encode(words):
    length=max(map(len,words))
    return np.array([[gates.index(g) for g in w]+[3]*(length-len(w)) for w in words],dtype=int)
def evaluate(matrices,initial,design):
    state=np.tile(initial,(len(design),1))
    for gate_ids in design.T:
        state=np.einsum("wij,wj->wi",matrices[gate_ids],state)
    return state
def bounded(params,design):
    rotations=Rotation.from_rotvec(params[:9].reshape(3,3)).as_matrix()
    matrices=np.concatenate((rotations*params[9:12,None,None],[np.eye(3)]))
    z=evaluate(matrices,[0,0,1.],design)[:,2]
    return (params[12]*(1+z)+params[13]*(1-z))/2
