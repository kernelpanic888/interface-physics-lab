"""Conditional binomial sampling sensitivity, not a global confidence claim."""
import json,zipfile,re
from pathlib import Path
import numpy as np
import gst_structure_audit as a
N=512; rng=np.random.default_rng(20261206)
def run():
    with zipfile.ZipFile(a.ZIP) as z:
        p=next(n for n in z.namelist() if n.endswith('no_Iz.txt'));raw=z.read(p).decode()
    counts={}
    for l in raw.splitlines()[1:]:
        if not l.strip() or l.startswith('#'):continue
        label,*c=l.split();seq=tuple(re.findall(r'G[xyi]',label))
        counts[seq]=np.array([int(x) for x in c]).reshape(39,2)
    train=sorted(a.required(a.FID[:4]));hold=sorted(set(counts)-set(train))
    rows=[]
    for i in range(39):
        ns=np.array([counts[s][i].sum() for s in train]);ps=np.array([counts[s][i,0]/counts[s][i].sum() for s in train])
        obs=np.array([counts[s][i,0]/counts[s][i].sum() for s in hold])
        nn=np.array([counts[s][i].sum() for s in hold])
        samples=[];defects=[];invalid=0
        for k in rng.binomial(ns,ps,size=(N,len(train))):
            F,r,e,_=a.reconstruct(dict(zip(train,k/ns)),a.FID[:4])
            pred=np.array([a.pred(F,r,e,s) for s in hold])
            # Keep model predicted means unphysical if present.
            samples.append(pred)
            defects.append([a.spec(F)[g]['max_unit_modulus_defect'] for g in a.GATES])
            invalid+=np.sum((pred<0)|(pred>1))
        samples=np.array(samples);defects=np.array(defects)
        lo,hi=np.quantile(samples,[.025,.975],axis=0)
        # Simple conservative sampling add-on for held-out normalized counts.
        # Not a calibrated joint confidence interval; only sensitivity.
        hoeff=np.sqrt(np.log(40)/(2*nn))
        coverage=int(np.sum((obs>=lo-hoeff)&(obs<=hi+hoeff)))
        rows.append(dict(index=i,conditional_predictive_coverage=coverage,holdout=len(hold),
                         invalid_bootstrap_predictions=int(invalid),
                         max_modulus_defect_percentiles=np.quantile(defects,[.025,.5,.975],axis=0).tolist()))
    return {'schema':1,'draws_per_delay':N,'seed':20261206,'rows':rows}
if __name__=='__main__':print(json.dumps(run(),indent=2))
