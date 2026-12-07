"""Compare early signal information to the known-setting baseline."""
import json
from pathlib import Path
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

root=Path('results/IPD-187-setting-state')
root.mkdir(exist_ok=False)
source=json.loads(Path('results/IPD-185-predictive-state/features.json').read_text())
rows=[r for r in source if r['domain']=='original']
prior=json.loads(Path('results/IPD-186-parameter-forecast/forecasts.json').read_text())
graphs=prior['graph_features']
earlier=json.loads(Path('results/IPD-185-predictive-state/forecasts.json').read_text())
fields=['core','half_first','half_second','gate','log_half_power','effective_rank','log_condition']
settings=[5,20,95]
def design(records,kind):
    result=[]
    for row in records:
        nominal=np.array([row['setting']==s for s in settings],float)
        state=np.array([row[k] for k in fields])
        v=np.r_[nominal,state]
        if kind=='topology':
            v=np.r_[v,graphs[row['group']]]
        if kind=='interactions':
            v=np.r_[v,(nominal[:,None]*state[None,:]).ravel()]
        result.append(v)
    return np.array(result)

folds=[]
for graph in graphs:
    train=[r for r in rows if r['group']!=graph]
    test=[r for r in rows if r['group']==graph]
    y=np.array([r['D'] for r in train])
    actual=np.array([r['D'] for r in test])
    old,=[r for r in prior['folds'] if r['network']==graph]
    own,=[r for r in earlier if r['tag']==f'original:{graph}']
    assert [r['actual'] for r in old['predictions']]==actual.tolist()
    assert [r['actual'] for r in own['predictions']]==actual.tolist()
    pred={'setting_mean':np.array([r['setting_mean'] for r in old['predictions']]),
          'joint_only':np.array([r['joint'] for r in own['predictions']])}
    for name in ['state','topology','interactions']:
        X=design(train,name)
        scaler=StandardScaler().fit(X)
        pred[name]=Ridge(alpha=1).fit(scaler.transform(X),y).predict(scaler.transform(design(test,name)))
    def profile(v):
        return [float(np.mean(v[[r['setting']==s for r in test]])) for s in settings]
    def trough(v):
        a=profile(v)
        return bool(a[1]<min(a[0],a[2]))
    folds.append(dict(network=graph,actual_profile=profile(actual),actual_trough=trough(actual),
                      profiles={k:profile(v) for k,v in pred.items()},
                      mae={k:float(np.mean(abs(v-actual))) for k,v in pred.items()},
                      trough={k:trough(v) for k,v in pred.items()},
                      predictions=[dict(setting=r['setting'],repeat=r['repeat'],actual=float(actual[i]),
                                        **{k:float(v[i]) for k,v in pred.items()}) for i,r in enumerate(test)]))
(root/'forecasts.json').write_text(json.dumps(folds,indent=2)+'\n')
for name in pred:
    print(name,np.mean([r['mae'][name] for r in folds]),
          sum(r['trough'][name]==r['actual_trough'] for r in folds))
r17=next(r for r in folds if r['network']=='R17')
print('R17',r17['actual_profile'],r17['profiles'])
