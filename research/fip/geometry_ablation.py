"""FIP-44: compare nominal rotations and nested calibration models."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares, lsq_linear

root = Path(__file__).resolve().parent
physical = json.loads((root/"bounded_channel.json").read_text())
calibration = json.loads((root/"calibration_sensitivity.json").read_text())
assert physical["train"] == calibration["words"]
assert physical["sha256"] == calibration["archive"]
train = physical["train"]
test = physical["test"]
targets = physical["target"]
words = train + test + targets
def orientation(word):
    x,y,z = 0,0,1
    for g in word:
        if g=="x":
            y,z=-z,y
        elif g=="y":
            x,z=z,-x
        else:
            assert g=="i"
    return x,y,z
z = np.array([orientation(w)[2] for w in words])
powers = np.array([[w.count(g) for g in "ixy"] for w in words])
def predict(params):
    q = z*np.prod(params[:3]**powers,axis=1)
    return ((1+q)*params[3]+(1-q)*params[4])/2
N=len(train)
ideal=(1+z)/2
rows=[]
for i, old in enumerate(physical["rows"]):
    assert old["delay"]==calibration["delays"][i]
    y=np.array(calibration["calibration_counts"][i])/calibration["totals"][i]
    endpoint=lsq_linear(np.column_stack((ideal[:N],1-ideal[:N])),y,bounds=(0,1))
    assert endpoint.success
    fits=[least_squares(lambda p:predict(p)[:N]-y,[d,d,d,*endpoint.x],bounds=(0,1)) for d in (.99,.8)]
    best=min((f for f in fits if f.success),key=lambda f:f.cost)
    predictions=np.array([ideal[N:],predict(np.r_[1,1,1,endpoint.x])[N:],predict(best.x)[N:],old["bounded"]])
    errors=np.mean((predictions[:,:len(test)]-old["observed"])**2,axis=1)
    assert abs(errors[-1]-old["errors"][0])<1e-12
    contrasts=abs(predictions[:,-4::2]-predictions[:,-3::2])
    rows.append(dict(delay=old["delay"],params=[endpoint.x.tolist(),best.x.tolist()],mse=errors.tolist(),
                     predictions=predictions.tolist(),contrasts=contrasts.tolist()))
loss=np.array([r["mse"] for r in rows])
other=np.array([r["contrasts"] for r in rows if r["delay"]!=500])
summary=dict(rmse=np.sqrt(loss.mean(axis=0)).tolist(),wins=(loss[:,1:]<loss[:,:-1]).sum(axis=0).tolist(),
             orientations=[orientation(w) for w in targets],first=next(r["contrasts"] for r in rows if r["delay"]==500),
             other_range=np.quantile(other,[0,.5,1],axis=0).tolist(),
             both=((other[:,:,0]<=.05)&(other[:,:,1]>=.25)).sum(axis=0).tolist())
print(summary)
(root/"geometry_ablation.json").write_text(json.dumps(dict(models=["ideal","readout","contractions","rotations"],test=test,targets=targets,summary=summary,rows=rows),indent=2)+"\n")
