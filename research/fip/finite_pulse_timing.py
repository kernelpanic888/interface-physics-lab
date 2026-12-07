"""Small-detuning phase sensitivity in an ideal finite-pulse Ramsey model."""
import json
import numpy as np
from scipy.spatial.transform import Rotation


def profile(tau, shape, n):
    u=(np.arange(n)+.5)/n
    envelope=np.ones(n) if shape=='rectangle' else np.exp(-.5*((u-.5)*6)**2)
    dt=tau/n
    return envelope*(np.pi/2)/(envelope.sum()*dt),dt


def phase_slope(tau, delay, shape, n, h):
    drive,dt=profile(tau,shape,n)
    def phase(delta):
        r=np.array([0.,0.,1.])
        for amplitude in drive:
            r=Rotation.from_rotvec([amplitude*dt,0,delta*dt]).apply(r)
        r=Rotation.from_rotvec([0,0,delta*delay]).apply(r)
        z=[]
        for phi in [0,np.pi/2,np.pi,3*np.pi/2]:
            after=r.copy()
            for amplitude in drive:
                after=Rotation.from_rotvec([amplitude*np.cos(phi)*dt,
                                             amplitude*np.sin(phi)*dt,delta*dt]).apply(after)
            z.append(after[2])
        c=(z[0]-z[2])/2
        s=(z[1]-z[3])/2
        return np.arctan2(-s,-c)
    return (phase(h)-phase(-h))/(2*h)


def run():
    rows=[]
    for shape in ['rectangle','gaussian']:
        for tau in [.025,.05,.10]:
            drive,dt=profile(tau,shape,20000)
            theta=np.cumsum(drive)*dt-drive*dt/2
            correction=2*np.sum(np.sin(theta))*dt
            slopes=[phase_slope(tau,.35,shape,n,h) for n,h in [(500,.001),(1000,.0005)]]
            assert abs(slopes[-1]-(.35+correction))<1e-6
            assert abs(slopes[-1]-slopes[0])<1e-6
            rows.append(dict(shape=shape,tau=tau,integral_correction=float(correction),
                             simulated_slopes=slopes,start_separation=.35+tau,
                             effective_ratio=float(correction/tau)))
    return rows


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
