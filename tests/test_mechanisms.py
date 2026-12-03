import tempfile,subprocess
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from src.mechanisms import circuit,parameters,filtered,comparison_values,swap_attribution,BIN

def physical_rhs(t,x,omega,k,sign=-1):
 a,b,c=x.reshape(5,3).T
 R1,R2,R4,R6,R8,R9,R7,RC,R15,R10,R11,R12,R13,R14=2e6,200e3,100e3,5e6,10e3,10e3,100e3,58e3,500e3,100e3,100e3,150e3,68e3,10e3
 C1=C2=C3=1e-9
 threshold=.7+.7*R14/R13+9*R14/R13
 G=np.where(a<=threshold,0,R12/R14*a-9*R12/R13-.7*(R12/R13+R12/R14))
 adj=np.eye(5,k=1)+np.eye(5,k=-1);diff=adj@b-adj.sum(1)*b
 da=-(a+R1/R2*b+R1/R4*c)/(R1*C1)
 db=-(-sign*R6*R8/(R9*R7)*a+(1-R6*R8/(RC*R7))*b-k*R6/R15*diff)/(R6*C2)
 dc=-(-R10/R11*G+c)/(R10*C3)
 return (np.stack((da,db,dc),axis=-1)*omega[:,None]).ravel()

def test_source_circuit_integration():
 assert BIN.exists(),'compile source integrator first'
 with tempfile.TemporaryDirectory() as folder:
  for k in (0,.5,1):
   x,w=parameters(0,0);count=61;t=np.arange(count)/30000
   reference=solve_ivp(physical_rhs,(0,t[-1]),x,args=(w,k,1),method='DOP853',rtol=1e-11,atol=1e-12,t_eval=t).y.T
   a=circuit(0,0,k,Path(folder),sub=4,count=count,full=True,sign=1);b=circuit(0,0,k,Path(folder),sub=8,count=count,full=True,sign=1)
   assert np.max(np.abs(a-reference))<1e-4;assert np.max(np.abs(a-b))<1e-4

def test_rank_swap_additivity_and_scale_invariance():
 adj=np.eye(5,k=1)+np.eye(5,k=-1);rng=np.random.default_rng(42);q=rng.uniform(size=(5,5));q=q+q.T
 a=comparison_values(q,adj);b=comparison_values(np.exp(q),adj);np.testing.assert_array_equal(a,b)
 edge,comp,change=swap_attribution(a,a);assert edge==comp==change==0
 b=a.copy();b[:,0]=0;edge,comp,change=swap_attribution(a,b);assert edge<=0;assert comp==0;assert abs(edge-change)<1e-15

def test_causal_filter_no_future_leakage_and_shape():
 x=np.zeros((1000,5));x[500:]=1;y=filtered(x,'causal');assert np.max(np.abs(y[:500]))==0;assert y.shape==x.shape
 np.testing.assert_array_equal(filtered(x,'none'),x)


def test_literal_source_escape_is_retained():
 with tempfile.TemporaryDirectory() as folder:
  try:circuit(0,0,0,Path(folder),count=61,full=True)
  except subprocess.CalledProcessError as e:assert e.returncode==5
  else:raise AssertionError('Expected source-literal gate failure')
  partial=np.fromfile(Path(folder)/'integration-output.bin',dtype='<f8').reshape(-1,15)
  x,w=parameters(0,0);t=np.arange(len(partial))/30000
  ref=solve_ivp(physical_rhs,(0,t[-1]),x,args=(w,0,-1),method='DOP853',rtol=1e-11,atol=1e-12,t_eval=t).y.T
  np.testing.assert_allclose(partial[:16],ref[:16],rtol=0,atol=1e-4)
  final=solve_ivp(physical_rhs,(0,.002),x,args=(w,0,-1),method="DOP853",rtol=1e-11,atol=1e-12)
  assert np.abs(final.y).max()>1e6
