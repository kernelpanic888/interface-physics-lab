"""Predict record-level edge ranking from pre-score phase and design features."""
import csv
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from src.baseline import lagged
from src.evaluate import load
from src.inspect_data import digest
from src.topology import unique,prediction_scores,ranking_metrics

root=Path('results/IPD-185-predictive-state')
root.mkdir(exist_ok=False)
outputs=Path(sys.argv[1])
features=['core','half_first','half_second','gate','log_half_power','effective_rank','log_condition']
rows=[]
inputs={}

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

for i in range(1,21):
    net=f'R{i}'
    graph=Path('results/IPD-142-full-feedback')/f'{net}-adjacency.txt'
    A=np.loadtxt(graph);inputs[str(graph)]=digest(graph)
    idx=np.triu_indices(28,1)
    for setting in (5,20,95):
        for rep in (1,3):
            path=unique(Path('data/raw/ipd90' if i<=10 else 'data/raw/ipd09')/net,f'ST_{setting}_{rep}.dat')
            inputs[str(path)]=digest(path)
            y=load(path)
            assert y.shape==(30000,28)
            s=prediction_scores(y[:15000],y[15000:])['conditional']
            rows.append(dict(domain='original',group=net,setting=setting,repeat=rep,
                             D=ranking_metrics(A[idx],s[idx])['auc'],**state(y[:15000])))
    print(net,flush=True)

for resistance in (55,60,65,70,75):
    folder=Path('results/IPD-181-star-state-match' if resistance==55 else f'results/IPD-184-star-R{resistance}')
    path=outputs/('ipd180' if resistance==55 else 'ipd183')/f'R_{resistance}.zip'
    receipt=json.loads((folder/'archive.json').read_text())
    assert digest(path)==receipt['sha256']
    metrics=list(csv.DictReader((folder/'metrics.csv').open()))
    with zipfile.ZipFile(path) as archive:
        for r in metrics:
            payload=archive.read(f'R_{resistance}/Exp_{r["repeat"]}/Muestra_{r["ordinal"]}.dat')
            assert hashlib.sha256(payload).hexdigest()==r['sha256']
            y=np.loadtxt(io.BytesIO(payload),max_rows=15000)
            rows.append(dict(domain='star',group=f'R{resistance}',setting=int(r['ordinal']),repeat=int(r['repeat']),
                             D=float(r['D_hub1']),**{f'D_hub{i}':float(r[f'D_hub{i}']) for i in range(1,7)},**state(y)))
    print('star',resistance,len(metrics),flush=True)
(root/'features.json').write_text(json.dumps(rows,indent=2)+'\n')
(root/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')

def evaluate(train,test,y_train_key,y_test_key,tag):
    target=np.array([r[y_train_key] for r in train])
    actual=np.array([r[y_test_key] for r in test])
    predictions={'mean':np.full(len(test),target.mean())}
    for name,fields in [('core',features[:1]),('joint',features)]:
        X=np.array([[r[k] for k in fields] for r in train])
        Z=np.array([[r[k] for k in fields] for r in test])
        scaler=StandardScaler().fit(X)
        model=Ridge(alpha=1).fit(scaler.transform(X),target)
        predictions[name]=model.predict(scaler.transform(Z))
    return dict(tag=tag,n_train=len(train),n_test=len(test),
                mae={k:float(np.mean(abs(v-actual))) for k,v in predictions.items()},
                predictions=[dict(group=r['group'],setting=r['setting'],repeat=r['repeat'],actual=float(a),
                                  **{k:float(v[i]) for k,v in predictions.items()})
                             for i,(r,a) in enumerate(zip(test,actual))])
original=[r for r in rows if r['domain']=='original']
star=[r for r in rows if r['domain']=='star']
result=[]
for group in sorted({r['group'] for r in original}):
    result.append(evaluate([r for r in original if r['group']!=group],[r for r in original if r['group']==group],'D','D',f'original:{group}'))
for hub in range(1,7):
    key=f'D_hub{hub}'
    for group in sorted({r['group'] for r in star}):
        test=[r for r in star if r['group']==group]
        result.append(evaluate([r for r in star if r['group']!=group],test,key,key,f'star{hub}:{group}'))
        result.append(evaluate(original,test,'D',key,f'original-to-star{hub}:{group}'))
    for group in sorted({r['group'] for r in original}):
        result.append(evaluate(star,[r for r in original if r['group']==group],key,'D',f'star{hub}-to-original:{group}'))
(root/'forecasts.json').write_text(json.dumps(result,indent=2)+'\n')
