"""Integrate matched graph changes starting from the dyad orbit."""
import csv
import json
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from src.inspect_data import digest
from src.topology import prediction_scores, ranking_metrics

out=Path('results/IPD-178-normalized')
raw=Path('data/raw/ipd178')
out.mkdir(exist_ok=False)
raw.mkdir(exist_ok=False)
binary=raw/'circuit'
subprocess.run(['c++','-O3','-std=c++17','scripts/circuit_ipd178.cpp','-o',str(binary)],check=True)
n=14
base=np.eye(n,dtype=int)+np.roll(np.eye(n,dtype=int),1,axis=1)
regular=base+np.roll(np.eye(n,dtype=int),2,axis=1)
hetero=base.copy()
for i in range(n):
    allowed=[j for j in range(7) if not base[i,j]]
    j=allowed[i%len(allowed)]
    hetero[i,j]=1
graphs={}
for key,B in [('regular',regular),('hetero',hetero)]:
    A=np.block([[np.zeros_like(B),B],[B.T,np.zeros_like(B)]])
    assert A.sum()==84 and np.all(A.sum(0)>0)
    graphs[key]=A
    assert np.array_equal(A,np.loadtxt(Path('results/IPD-177-degree-intervention')/f'{key}.txt'))
    np.savetxt(out/f'{key}.txt',A,fmt='%d')
ref=Path('results/IPD-174-exchange-smooth/orbits.json')
orbits=json.loads(ref.read_text())
models={'rate1':('typical',58,1.),'preferred':('typical',58,.9),'rc60':('typical',60,.9),'lowdiode':('low_v',56,1.)}
tables=[Path('results/IPD-138-smooth-diode')/f'{s}.bin' for s in ['typical','low_v','typical']]
inputs={str(p):digest(p) for p in [ref,*tables]}
jobs=[]
for model,(diode,rc,rate) in models.items():
    scales=out/f'{model}-scales.txt'
    np.savetxt(scales,np.tile([1,rc,rate,int(diode=='low_v')],(28,1)),fmt='%.17g')
    for gain in [.06,.20,.285]:
        o,=[o for o in orbits if o['model']==model and o['K']==gain and o['steps']==256]
        state=np.repeat(np.array(o['initial']).reshape(2,3),14,axis=0)
        for seed in [17701,17702]:
            initial=out/f'{model}-{gain}-{seed}-initial.txt'
            np.savetxt(initial,state+np.random.default_rng(seed).normal(0,.001,state.shape),fmt='%.17g')
            assert initial.read_bytes()==(Path('results/IPD-177-degree-intervention')/initial.name).read_bytes()
            for graph in graphs:
                for steps in [16,32]:
                    jobs.append((model,gain,seed,graph,steps,initial,scales))
def run(job):
    model,gain,seed,graph,steps,initial,scales=job
    key=f'{model}-{gain}-{seed}-{graph}-{steps}'
    target=raw/key
    p=subprocess.run([str(binary),str(out/f'{graph}.txt'),str(initial),str(target),str(steps),
                      str(scales),str(gain/3),*map(str,tables)],capture_output=True,text=True)
    row=dict(model=model,K=gain,seed=seed,graph=graph,steps=steps,status=p.returncode)
    if p.returncode==0:
        trace=Path(str(target)+'-0.bin')
        y=np.fromfile(trace,dtype=np.float64).reshape(30000,28)
        def spread(v):
            v=v.reshape(-1,2,14)
            return float(np.sqrt(np.mean((v-v.mean(axis=2,keepdims=True))**2)))
        score=prediction_scores(y[15000:22500],y[22500:])['conditional']
        idx=np.triu_indices(28,1)
        row.update(early=spread(y[:3000]),late=spread(y[15000:]),
                   D=ranking_metrics(graphs[graph][idx],score[idx])['auc'],sha256=digest(trace))
    print(key,row['status'],flush=True)
    return row
with ThreadPoolExecutor(max_workers=4) as executor:
    rows=list(executor.map(run,jobs))
fields=list(next(r for r in rows if r['status']==0))
with (out/'metrics.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
(out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
