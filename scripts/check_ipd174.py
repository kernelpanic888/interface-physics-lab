"""Continue smooth-law exchange branches with compiled RK4 map/tangent."""
import csv,json,subprocess,ctypes as C
from pathlib import Path
import numpy as np
from scipy.optimize import root
from src.inspect_data import digest
out=Path('results/IPD-174-exchange-smooth');out.mkdir(exist_ok=False)
raw=Path('data/raw/ipd174');raw.mkdir(exist_ok=False)
libpath=raw/'circuit.dylib';subprocess.run(['c++','-O3','-std=c++17','-dynamiclib','scripts/circuit_ipd174.cpp','-o',str(libpath)],check=True)
lib=C.CDLL(str(libpath));ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.initialize.argtypes=[C.c_char_p,C.c_double,C.c_double];lib.initialize.restype=C.c_int
lib.flow.argtypes=[C.c_double,ptr,C.c_double,C.c_int,ptr,C.c_void_p];lib.flow.restype=C.c_int
lib.trace.argtypes=[C.c_double,ptr,C.c_double,C.c_int,C.c_int,ptr];lib.trace.restype=C.c_int
def flow(k,v,T,steps,tangent=False):
 v=np.ascontiguousarray(v,dtype=np.float64);result=np.empty(6);m=np.empty((6,6)) if tangent else None
 status=lib.flow(k,v,T,steps,result,None if m is None else m.ctypes.data_as(C.c_void_p))
 if status:raise ValueError(f'flow status {status}')
 return (result,m) if tangent else result
def swap(v):return np.r_[v[3:],v[:3]]
def unpack(q):return np.r_[q[0],0.,q[1:5]]
source=Path('results/IPD-169-smooth-floquet/orbits.json')
orbits=json.loads(source.read_text());inputs={str(source):digest(source)}
models=[('rate1','typical',58,1.),('preferred','typical',58,.9),('rc60','typical',60,.9),('lowdiode','low_v',56,1.)]
grid=[i/100 for i in range(11)]+[.12,.15,.20,.25,.285,.30]
rows=[];attempts=[];details=[]
def write(name,items):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=items[0]);w.writeheader();w.writerows(items)
for name,diode,rc,rate in models:
 p=Path('results/IPD-138-smooth-diode')/f'{diode}.bin';inputs[str(p)]=digest(p)
 assert lib.initialize(str(p).encode(),rc,rate)==0
 a=[x for x in orbits if x['model']==name and x['cycles']==2]
 if not a:
  for k in grid:rows.append(dict(model=name,K=k,accepted=0,period=None,exchange_closure=None,full_closure=None,difference_rms=None,phase1=None,phase2=None,unit128=None,unit256=None,max128=None,max256=None,status='no source orbit'))
  continue
 a=a[0];v=np.array(a['initial']);T=a['period_seconds']*10000/2
 v2=flow(0,np.r_[v,v],T,256)[:3];init=np.r_[v[0],v[2],v2,T]
 seeds=[]
 for k in grid:
  guesses=[('initial',init)] if not seeds else [('last',seeds[-1][1])]
  if len(seeds)>1:
   old_k,old=seeds[-2];last_k,last=seeds[-1];guesses.insert(0,('secant',last+(last-old)*(k-last_k)/(last_k-old_k)))
  row=dict(model=name,K=k,accepted=0,period=None,exchange_closure=None,full_closure=None,difference_rms=None,phase1=None,phase2=None,unit128=None,unit256=None,max128=None,max256=None,status='no accepted branch')
  for label,guess in guesses:
   for steps in (128,256):
    def residual(q):
     if not 4<q[-1]<16:return np.r_[np.ones(5),5+q[-1]]
     v=unpack(q)
     try:return flow(k,v,q[-1],steps)-swap(v)
     except ValueError:return np.full(6,10.)
    fit=root(residual,guess,tol=1e-10);guess=fit.x
    error=float(np.linalg.norm(residual(fit.x)))
    attempts.append(dict(model=name,K=k,guess=label,steps=steps,success=int(fit.success),closure=error,period=float(fit.x[-1]),parameters=json.dumps(fit.x.tolist()),message=str(fit.message)))
    if error>1e-5:break
   if steps!=256 or error>1e-7:continue
   q=fit.x;v=unpack(q);T=float(q[-1])
   if not 6<=T<=12:continue
   try:
    zz,M=flow(k,v,2*T,256,True);closure=float(np.linalg.norm(zz-v))
    if closure>1e-6 or np.linalg.norm(v[:3]-v[3:])<.01:continue
    zz128,M128=flow(k,v,2*T,128,True)
    y=np.empty((2048,2));assert lib.trace(k,v,2*T,256,2048,y)==0
    diff=float(np.sqrt(np.mean((y[:,0]-y[:,1])**2)))
    if diff<.01:continue
    fft=np.fft.rfft(y,axis=0);ph=np.angle(fft[1:3,1]/fft[1:3,0])
    result={}
    for steps,M0 in [(128,M128),(256,M)]:
     eig=np.linalg.eigvals(M0);unit=np.argmin(abs(eig-1));result[f'unit{steps}']=float(abs(eig[unit]-1));result[f'max{steps}']=float(max(abs(np.delete(eig,unit))))
     details.append(dict(model=name,K=k,steps=steps,initial=v.tolist(),half_period_seconds=T/10000,values=[[z.real,z.imag] for z in eig],full_closure=closure if steps==256 else float(np.linalg.norm(zz128-v))))
    row.update(accepted=1,period=T/10000,exchange_closure=error,full_closure=closure,difference_rms=diff,phase1=float(ph[0]),phase2=float(ph[1]),status='ok',**result)
    seeds.append((k,q));break
   except (ValueError,AssertionError):continue
  rows.append(row);print(name,k,row['accepted'],row['max256'],flush=True)
  write('branch.csv',rows);write('attempts.csv',attempts);(out/'orbits.json').write_text(json.dumps(details,indent=2)+'\n')
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
assert len(rows)==68
