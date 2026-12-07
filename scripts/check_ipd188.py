"""Score all 303 R17 archived recordings without expanding files on disk."""
import csv
import hashlib
import io
import json
import subprocess
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.inspect_data import digest
from src.baseline import lagged
from src.topology import prediction_scores,ranking_metrics

root=Path('results/IPD-188-R17-full')
root.mkdir(exist_ok=False)
archive=Path('data/raw/R17.7z')
assert digest(archive,'md5')=='c7a431e96acddd2b0cb5ea372bbd073b'
graph=Path('results/IPD-142-full-feedback/R17-adjacency.txt')
A=np.loadtxt(graph)
idx=np.triu_indices(28,1)
prior=json.loads(Path('results/IPD-185-predictive-state/features.json').read_text())

def state(v):
    n=len(v)
    spec=np.fft.rfft(v-v.mean(0),axis=0)
    power=np.median(abs(spec)**2,axis=1)
    peak=10+int(np.argmax(power[10:n//4+1]))
    f=np.arange(len(spec))
    phases=[]
    powers=[]
    for center,width in [(peak,max(1,peak*20/1164)),(peak/2,max(1,peak/2*10/582))]:
        masked=spec*(abs(f-center)<=width)[:,None]
        powers.append(np.sum(abs(masked)**2))
        phases.append(np.exp(1j*np.angle(hilbert(np.fft.irfft(masked,n=n,axis=0),axis=0)[n//10:-n//10:30])))
    c=abs(phases[0].mean(1));h=abs(phases[1].mean(1));q=abs((phases[1]**2).mean(1))
    z=(v-v.mean(0))/np.maximum(v.std(0),1e-12)
    a,_=lagged(z,2);a=a.reshape(len(a),-1);a-=a.mean(0)
    eig=np.maximum(np.linalg.eigvalsh(a.T@a/len(a)),0)
    p=eig/eig.sum();p=p[p>0]
    return dict(core=float(c.mean()),half_first=float(h.mean()),half_second=float(q.mean()),
                gate=float(np.mean((c>=.75)&(h<=.35)&(q>=.75))),
                log_half_power=float(np.log10(max(powers[1],1e-20)/max(powers[0],1e-20))),
                effective_rank=float(np.exp(-np.sum(p*np.log(p)))/len(eig)),
                log_condition=float(np.log10((eig[-1]+.01)/(eig[0]+.01))))

rows=[]
for setting in range(101):
    for rep in (1,2,3):
        name=f'ST_{setting}_{rep}.dat'
        p=subprocess.run(['7zz','x','-so',str(archive),name],capture_output=True,check=True)
        assert p.stdout
        y=np.loadtxt(io.BytesIO(p.stdout))
        assert y.shape==(30000,28) and np.isfinite(y).all()
        sha=hashlib.sha256(p.stdout).hexdigest()
        score=prediction_scores(y[:15000],y[15000:])['conditional']
        row=dict(setting=setting,repeat=rep,sha256=sha,D=ranking_metrics(A[idx],score[idx])['auc'],**state(y[:15000]))
        if setting in (5,20,95) and rep in (1,3):
            old,=[x for x in prior if x['domain']=='original' and x['group']=='R17' and x['setting']==setting and x['repeat']==rep]
            for key in ['D','core','half_first','half_second','gate','log_half_power','effective_rank','log_condition']:
                assert abs(row[key]-old[key])<1e-12,(key,row[key],old[key])
        rows.append(row)
    if setting%10==0:print(setting,flush=True)
with (root/'metrics.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(root/'inputs.json').write_text(json.dumps({str(archive):digest(archive),str(graph):digest(graph)},indent=2)+'\n')
