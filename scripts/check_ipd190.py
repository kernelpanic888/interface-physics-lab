"""Spatial features with fixed degree-preserving node label controls."""
import json
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from src.inspect_data import digest
from src.evaluate import load
from src.topology import unique
root=Path('results/IPD-190-spatial-graphs')
root.mkdir(exist_ok=False)
base=Path('results/IPD-185-predictive-state')
inputs=json.loads((base/'inputs.json').read_text())
rows=[r for r in json.loads((base/'features.json').read_text()) if r['domain']=='original']
states=['core','half_first','half_second','gate','log_half_power','effective_rank','log_condition']
modes=['observed']+[str(i) for i in range(19001,19009)]
idx=np.triu_indices(28,1)
for row in rows:
    net=row['group'];n=int(net[1:])
    graph=Path('results/IPD-142-full-feedback')/f'{net}-adjacency.txt'
    assert digest(graph)==inputs[str(graph)]
    A=np.loadtxt(graph);degree=A.sum(0);_,V=np.linalg.eigh(np.diag(degree)-A);basis=V[:,-7:]
    edge=A[idx]>0
    path=unique(Path('data/raw/ipd90' if n<=10 else 'data/raw/ipd09')/net,f'ST_{row["setting"]}_{row["repeat"]}.dat')
    assert digest(path)==inputs[str(path)]
    y=load(path)[:15000];length=len(y)
    spec=np.fft.rfft(y-y.mean(0),axis=0);f=np.arange(len(spec))
    peak=10+int(np.argmax(np.median(abs(spec[10:length//4+1])**2,axis=1)))
    b=spec*(abs(f-peak/2)<=max(1,peak/2*10/582))[:,None]
    def ph(z):
        return np.exp(1j*np.angle(hilbert(np.fft.irfft(z,n=length,axis=0),axis=0)[length//10:-length//10:30]))
    h=ph(b);c=ph(spec*(abs(f-peak)<=max(1,peak*20/1164))[:,None]);axis=(h*h).mean(1)
    ok=(abs(c.mean(1))>=.75)&(abs(h.mean(1))<=.35)&(abs(axis)>=.75)
    spin=np.where((h*np.exp(-.5j*np.angle(axis))[:,None]).real>=0,1,-1)
    row['spatial']={}
    for mode in modes:
        perm=np.arange(28)
        if mode!='observed':
            rng=np.random.default_rng(int(mode))
            for d in np.unique(degree):
                ids=np.flatnonzero(degree==d);perm[ids]=rng.permutation(ids)
        p=h[:,perm];pair=(p.conj().T@p/len(p)).real[idx]
        g=spin[ok][:,perm]
        row['spatial'][mode]=[float(np.sum(abs(b[:,perm]@basis)**2)/np.sum(abs(b)**2)),
                              float(pair[edge].mean()-pair[~edge].mean()),
                              float(np.mean(g[:,idx[0]][:,edge]!=g[:,idx[1]][:,edge])) if ok.any() else 0.]
    assert abs(row['gate']-ok.mean())<1e-12
(root/'features.json').write_text(json.dumps(rows,indent=2)+'\n')
def fit(X,y,Z):
    scaler=StandardScaler().fit(X)
    return Ridge(alpha=1).fit(scaler.transform(X),y).predict(scaler.transform(Z))
def vector(r,mode):
    return np.r_[[r[k] for k in states],r['spatial'][mode]] if mode else np.array([r[k] for k in states])
settings=[5,20,95]
folds=[]
for group in sorted({r['group'] for r in rows}):
    train=[r for r in rows if r['group']!=group];test=[r for r in rows if r['group']==group]
    actual=np.array([r['D'] for r in test]);Y=np.array([r['D'] for r in train])
    means={s:np.mean([r['D'] for r in train if r['setting']==s]) for s in settings}
    base=np.array([means[r['setting']] for r in test]);pred={'mean':base}
    for mode in [None,*modes]:
        key=mode or 'state'
        def design(a):
            return np.array([np.r_[[r['setting']==s for s in settings],vector(r,mode)] for r in a])
        pred[key]=fit(design(train),Y,design(test))
        centers={s:np.mean([vector(r,mode) for r in train if r['setting']==s],axis=0) for s in settings}
        def centered(a):
            return np.array([vector(r,mode)-centers[r['setting']] for r in a])
        pred['residual_'+key]=base+fit(centered(train),Y-np.array([means[r['setting']] for r in train]),centered(test))
    strong=np.array([r['setting']==95 for r in test])
    def trough(v):
        a=[np.mean(v[[r['setting']==s for r in test]]) for s in settings]
        return bool(a[1]<min(a[0],a[2]))
    folds.append(dict(group=group,actual_trough=trough(actual),
                      mae={k:float(np.mean(abs(v-actual))) for k,v in pred.items()},
                      strong_mae={k:float(np.mean(abs(v[strong]-actual[strong]))) for k,v in pred.items()},
                      trough={k:trough(v) for k,v in pred.items()},
                      predictions=[dict(setting=r['setting'],repeat=r['repeat'],actual=float(actual[i]),
                                        **{k:float(v[i]) for k,v in pred.items()}) for i,r in enumerate(test)]))
(root/'forecasts.json').write_text(json.dumps(folds,indent=2)+'\n')
for key in pred:print(key,np.mean([f['mae'][key] for f in folds]),np.mean([f['strong_mae'][key] for f in folds]),sum(f['trough'][key]==f['actual_trough'] for f in folds))
