"""Finite qubit geometry and held-out time generator controls."""
import json,numpy as np
rng=np.random.default_rng(20261206)
def crossmat(v):
    x,y,z=v
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0.]])
def rot(w,t):
    speed=np.linalg.norm(w)
    if speed==0:return np.eye(3)
    K=crossmat(w/speed);a=speed*t
    return np.eye(3)+np.sin(a)*K+(1-np.cos(a))*(K@K)
def read(A,n=None):
    p=(1+A)/2
    assert p.min()>=-1e-12 and p.max()<=1+1e-12
    if n is None:return 2*p-1
    return 2*rng.binomial(n,np.clip(p,0,1))/n-1
def fit(A,dt):
    # The projection is a candidate fit, NOT independent evidence for isometry.
    U,_,Vt=np.linalg.svd(A);R=U@np.diag([1,1,np.linalg.det(U@Vt)])@Vt
    angle=np.arccos(np.clip((np.trace(R)-1)/2,-1,1))
    if angle<1e-12:return np.zeros(3)
    axis=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])/(2*np.sin(angle))
    return axis*angle/dt
def run():
    dt=1/8;times=np.arange(0,25)*dt
    max_generator=0.;max_prediction=0.;max_charge=0.;noise_pred=[];noise_base=[];noise_charge=[]
    for _ in range(128):
        w=rng.normal(size=3);w*=rng.uniform(.5,3)/np.linalg.norm(w)
        v=rng.normal(size=3);v/=np.linalg.norm(v)
        cal=read(rot(w,dt));est=fit(cal,dt)
        assert np.linalg.norm(cal.T@cal-np.eye(3))<1e-12
        max_generator=max(max_generator,float(np.linalg.norm(est-w)))
        for t in times[2:]:
            A=rot(w,t);pred=rot(est,t)
            max_prediction=max(max_prediction,float(np.linalg.norm(A-pred)))
            max_charge=max(max_charge,float(abs(est@(A@v)-est@v)))
        # Independent nominal preparations; phase generator fitted to first time only.
        A=read(rot(w,dt),4096);est=fit(A,dt)
        test=np.array([read(rot(w,t),4096) for t in times[2:]])
        model=np.array([rot(est,t) for t in times[2:]])
        noise_pred.append(float(np.sqrt(np.mean((model-test)**2))))
        noise_base.append(float(np.sqrt(np.mean((np.eye(3)-test)**2))))
        noise_charge.append(float(max(abs(est@(rot(w,t)@v)-est@v) for t in times[2:])))
    assert max_generator<1e-11 and max_prediction<1e-10 and max_charge<1e-10
    # Every individual map is an isometry in a switched control, but no common
    # nonzero linear conserved charge: rotate about x, then about y.
    wx=np.array([1.,0,0]);wy=np.array([0.,1,0])
    def switched(t):return rot(wy,max(t-1,0))@rot(wx,min(t,1))
    mats=[switched(t) for t in times]
    assert max(np.linalg.norm(A.T@A-np.eye(3)) for A in mats)<1e-12
    C=np.concatenate([A.T-np.eye(3) for A in mats])
    sing=np.linalg.svd(C,compute_uv=False)
    assert sing[-1]>0.1
    identity_fit=fit(read(switched(dt)),dt)
    v=np.array([0.,0.,1.]);drift=max(abs(identity_fit@(A@v)-identity_fit@v) for A in mats)
    assert drift>.1
    # Discrete time alias: distinct continuous generators yield equal all integer
    # samples; a half step distinguishes them. Nonparallel axes also produce
    # the same static transition kernel for all preps.
    w=np.array([0.,0.,1.]);w2=w+2*np.pi/dt*w
    alias=max(np.linalg.norm(rot(w,t)-rot(w2,t)) for t in times)
    half=np.linalg.norm(rot(w,dt/2)-rot(w2,dt/2))
    assert alias<1e-10 and half>2
    return dict(schema=1,dt=dt,trials=128,holdout_times=len(times[2:]),ideal_max_generator_error=max_generator,
        ideal_max_matrix_prediction_error=max_prediction,ideal_max_charge_drift=max_charge,
        finite_shot_control=dict(shots_per_transition_probability=4096,
         mean_model_rmse=float(np.mean(noise_pred)),mean_identity_rmse=float(np.mean(noise_base)),
         trials_model_better=sum(a<b for a,b in zip(noise_pred,noise_base)),
         max_charge_drift_median=float(np.median(noise_charge)),max_charge_drift_worst=max(noise_charge)),
        switched_control=dict(isometry_max_defect=max(float(np.linalg.norm(A.T@A-np.eye(3))) for A in mats),
         group_defect_1_plus_1=float(np.linalg.norm(switched(2)-switched(1)@switched(1))),
         common_fixed_axis_constraint_singular_values=sing.tolist(),frozen_axis_max_drift=float(drift)),
        alias_control=dict(w1=w.tolist(),w2=w2.tolist(),integer_times_max_matrix_difference=float(alias),
                           half_step_matrix_difference=float(half)))
if __name__=='__main__':print(json.dumps(run(),indent=2))
