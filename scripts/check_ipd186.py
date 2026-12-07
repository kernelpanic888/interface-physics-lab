"""Leave-graph-out prediction using only graph and known control setting."""
import json
from pathlib import Path
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from src.inspect_data import digest

root=Path('results/IPD-186-parameter-forecast')
root.mkdir(exist_ok=False)
source=Path('results/IPD-185-predictive-state/features.json')
observations=[r for r in json.loads(source.read_text()) if r['domain']=='original']
settings=[5,20,95]
graphs={}
inputs={str(source):digest(source)}
for i in range(1,21):
    name=f'R{i}'
    path=Path('results/IPD-142-full-feedback')/f'{name}-adjacency.txt'
    A=np.loadtxt(path)
    inputs[str(path)]=digest(path)
    d=A.sum(axis=0)
    lap=np.linalg.eigvalsh(np.diag(d)-A)
    local=np.divide(np.diag(A@A@A),d*(d-1),out=np.zeros_like(d),where=d>1)
    graphs[name]=[float(v) for v in [d.mean(),d.std(),np.mean(d==1),local.mean(),lap[1]/lap[-1],lap[-1]/d.mean()]]
def design(rows,interact):
    X=[]
    for r in rows:
        s=np.array([r['setting']==k for k in settings],dtype=float)
        g=np.array(graphs[r['group']])
        X.append(np.r_[s,g,(s[:,None]*g[None,:]).ravel()] if interact else np.r_[s,g])
    return np.array(X)
folds=[]
for name in graphs:
    train=[r for r in observations if r['group']!=name]
    test=[r for r in observations if r['group']==name]
    y=np.array([r['D'] for r in train])
    actual=np.array([r['D'] for r in test])
    pred={'global':np.full(len(test),y.mean()),
          'setting_mean':np.array([np.mean([r['D'] for r in train if r['setting']==t['setting']]) for t in test])}
    for key,interact in [('additive',False),('interaction',True)]:
        X=design(train,interact)
        scaler=StandardScaler().fit(X)
        model=Ridge(alpha=1).fit(scaler.transform(X),y)
        pred[key]=model.predict(scaler.transform(design(test,interact)))
    def trough(v):
        a=[np.mean(v[[r['setting']==s for r in test]]) for s in settings]
        return bool(a[1]<min(a[0],a[2]))
    folds.append(dict(network=name,mae={k:float(np.mean(abs(v-actual))) for k,v in pred.items()},
                      actual_trough=trough(actual),predicted_trough={k:trough(v) for k,v in pred.items()},
                      predictions=[dict(setting=r['setting'],repeat=r['repeat'],actual=float(actual[i]),
                                        **{k:float(v[i]) for k,v in pred.items()}) for i,r in enumerate(test)]))
(root/'forecasts.json').write_text(json.dumps(dict(graph_features=graphs,inputs=inputs,folds=folds),indent=2)+'\n')
for k in pred:
    print(k,np.mean([r['mae'][k] for r in folds]),sum(r['predicted_trough'][k]==r['actual_trough'] for r in folds),
          sum(r['predicted_trough'][k] for r in folds))
print('actual troughs',sum(r['actual_trough'] for r in folds))
