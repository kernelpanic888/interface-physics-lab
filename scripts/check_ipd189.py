"""Test spatial organization as a predictor of cross-repeat recognition."""
import csv
import hashlib
import io
import json
import subprocess
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

root=Path('results/IPD-189-spatial-repeat')
root.mkdir(exist_ok=False)
A=np.loadtxt('results/IPD-142-full-feedback/R17-adjacency.txt')
_,V=np.linalg.eigh(np.diag(A.sum(0))-A)
basis=V[:,-7:]
idx=np.triu_indices(28,1)
edges=A[idx]>0
archive=Path('data/raw/R17.7z')
rows=list(csv.DictReader(open('results/IPD-188-R17-full/metrics.csv')))
state=['core','half_first','half_second','gate','log_half_power','effective_rank','log_condition']
spatial=['high_share','edge_margin','cut']
for row in rows:
    s,r=int(row['setting']),int(row['repeat'])
    for k in ['D',*state]:row[k]=float(row[k])
    row.update(setting=s,repeat=r)
    payload=subprocess.run(['7zz','x','-so',str(archive),f'ST_{s}_{r}.dat'],capture_output=True,check=True).stdout
    assert hashlib.sha256(payload).hexdigest()==row['sha256']
    y=np.loadtxt(io.BytesIO(payload),max_rows=15000)
    n=len(y);spec=np.fft.rfft(y-y.mean(0),axis=0);f=np.arange(len(spec))
    peak=10+int(np.argmax(np.median(abs(spec[10:n//4+1])**2,axis=1)))
    b=spec*(abs(f-peak/2)<=max(1,peak/2*10/582))[:,None]
    high=np.sum(abs(b@basis)**2)/np.sum(abs(b)**2)
    def ph(z):
        return np.exp(1j*np.angle(hilbert(np.fft.irfft(z,n=n,axis=0),axis=0)[n//10:-n//10:30]))
    h=ph(b)
    c=ph(spec*(abs(f-peak)<=max(1,peak*20/1164))[:,None])
    axis=(h*h).mean(1)
    ok=(abs(c.mean(1))>=.75)&(abs(h.mean(1))<=.35)&(abs(axis)>=.75)
    spin=np.where((h*np.exp(-.5j*np.angle(axis))[:,None]).real>=0,1,-1)
    pair=(h.conj().T@h/len(h)).real[idx]
    row.update(high_share=float(high),edge_margin=float(pair[edges].mean()-pair[~edges].mean()),
               cut=float(np.mean(spin[ok][:,idx[0]][:,edges]!=spin[ok][:,idx[1]][:,edges])) if ok.any() else 0.)
    if s%20==0 and r==3:print(s,flush=True)
lookup={(r['repeat'],r['setting']):r for r in rows}
def matrix(records,fields):
    return np.array([[r[k] for k in fields] for r in records])
def predict(X,y,Z):
    scale=StandardScaler().fit(X)
    return Ridge(alpha=1).fit(scale.transform(X),y).predict(scale.transform(Z))
results=[]
for hold in (1,2,3):
    train=[r for r in rows if r['repeat']!=hold]; test=[r for r in rows if r['repeat']==hold]
    others=[r for r in (1,2,3) if r!=hold]
    actual=matrix(test,['D']).ravel()
    base=np.array([np.mean([lookup[r,t['setting']]['D'] for r in others]) for t in test])
    preds={'setting_mean':base}
    for name,fields in [('state',state),('spatial',state+spatial)]:
        def design(records):
            t=matrix(records,['setting'])/100
            return np.column_stack((t,t*t,matrix(records,fields)))
        preds[name]=predict(design(train),matrix(train,['D']).ravel(),design(test))
        X=[];Y=[];Z=[]
        for t in train:
            other=lookup[next(r for r in others if r!=t['repeat']),t['setting']]
            X.append([t[k]-other[k] for k in fields])
            Y.append(t['D']-other['D'])
        for t in test:
            Z.append([t[k]-np.mean([lookup[r,t['setting']][k] for r in others]) for k in fields])
        preds['residual_'+name]=base+predict(np.array(X),np.array(Y),np.array(Z))
    strong=np.array([r['setting']>=90 for r in test])
    results.append(dict(hold=hold,mae={k:float(np.mean(abs(v-actual))) for k,v in preds.items()},
                        strong_mae={k:float(np.mean(abs(v[strong]-actual[strong]))) for k,v in preds.items()},
                        predictions=[dict(setting=t['setting'],actual=float(actual[i]),**{k:float(v[i]) for k,v in preds.items()}) for i,t in enumerate(test)]))
(root/'features.json').write_text(json.dumps(rows,indent=2)+'\n')
(root/'forecasts.json').write_text(json.dumps(results,indent=2)+'\n')
for r in results:print(r['hold'],r['mae'],r['strong_mae'])
