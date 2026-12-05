"""Frozen external analog dataset audit, all settings, disjoint within-record splits."""
import csv,json,hashlib,io,re,zipfile
from pathlib import Path
import numpy as np
from scipy.signal import hilbert
from src.explanation import fit_scores,ranks,temporal_design
from src.local_geometry import local_candidates
from src.topology import decode_topology
from src.inspect_data import digest
p=Path('data/raw/ipd160');out=Path('results/IPD-160-external-analog');out.mkdir(exist_ok=False)
meta=Path('evidence/sources/zenodo-2026-intermittency/14113045.json')
def hashfile(p,algo):
 h=hashlib.new(algo)
 with p.open('rb') as f:
  for x in iter(lambda:f.read(1024**2),b''):h.update(x)
 return h.hexdigest()
d=json.loads(meta.read_text());archives={}
for f in d['files']:
 q=p/f['key'];assert q.stat().st_size==f['size']
 md5=hashfile(q,'md5');assert 'md5:'+md5==f['checksum']
 archives[str(q)]=dict(size=q.stat().st_size,md5=md5,sha256=hashfile(q,'sha256'))
(out/'archives.json').write_text(json.dumps(archives,indent=2)+'\n')
def write(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def scaled_design(train,test,lag):
 if 2*lag<=20:return temporal_design(train,test,h=lag,g=lag)
 # Extend the original contract for long physical-period lags; same centered 5k anchors.
 mu=train.mean(0);scale=np.maximum(train.std(0),1e-12)
 train=(train-mu)/scale;test=(test-mu)/scale
 warm=2*lag;start=(warm+len(train)-1-4999)//2
 if start<warm or start+4999>=len(train):raise ValueError("scaled lag exceeds available training rows")
 def xy(x,i):return np.stack((x[i-lag],x[i-2*lag]),axis=-1).reshape(len(i),-1),x[i]
 a,b=xy(train,start+np.arange(5000));c,d=xy(test,np.arange(warm,len(test)));am=a.mean(0);bm=b.mean(0)
 return a-am,b-bm,c-am,d-bm
rows=[];members=[];topologies={}
for net in ('ER','SW'):
 truth,encoding=decode_topology(np.loadtxt(p/f'Adj_{net}.dat'))
 _,cand=local_candidates(truth);matches=[(e,a,1/len(ps)) for e,ps in cand.items() for a in ps]
 edges,alt=(tuple(np.array([m[j] for m in matches]).T) for j in (0,1))
 weights=np.array([m[2] for m in matches]);weights/=weights.sum()
 leaf=np.flatnonzero(truth.sum(1)==1);parent=np.argmax(truth[leaf],axis=1) if len(leaf) else []
 old={k.stem:np.array_equal(truth,np.loadtxt(k)) for k in Path('results/IPD-142-full-feedback').glob('R*-adjacency.txt')}
 topologies[net]=dict(encoding=encoding,edges=int(truth.sum()/2),degrees=truth.sum(0).tolist(),leaf_count=len(leaf),eligible_edges=sum(bool(x) for x in cand.values()),matched_old=[k for k,v in old.items() if v])
 with zipfile.ZipFile(p/f'TS_{net}.zip') as z:
  assert z.testzip() is None
  fs={}
  for item in z.infolist():
   if item.is_dir():continue
   m=re.fullmatch(r'ST_(\d+)\.dat',Path(item.filename).name,re.I)
   if m:fs[int(m[1])]=item
   else:print('non-signal member',net,item.filename,flush=True)
  assert set(fs)==set(range(101)),(net,sorted(fs))
  assert len(fs)==101
  for i in range(101):
   item=fs[i];raw=z.read(item);sha=hashlib.sha256(raw).hexdigest()
   v=np.loadtxt(io.BytesIO(raw));assert v.shape==(30000,28) and np.isfinite(v).all()
   matches_old=[];numeric_matches=[];max_old_corr=[]
   if net=='ER':
    for folder in ('ipd90','ipd111','ipd09','ipd31','ipd69'):
     for file in (Path('data/raw')/folder/'R1').glob(f'ST_{i}_*.dat'):
      if file.is_file():
       if digest(file)==sha:matches_old.append(str(file))
       prev=np.loadtxt(file)
       if prev.shape==v.shape:
        if np.array_equal(prev,v):numeric_matches.append(str(file))
        c=np.mean((v-v.mean(0))*(prev-prev.mean(0)),axis=0)/np.maximum(v.std(0)*prev.std(0),1e-12)
        max_old_corr.append(float(np.mean(abs(c))))
   members.append(dict(network=net,index=i,member=item.filename,size=item.file_size,crc32=f'{item.CRC:08x}',sha256=sha,exact_old_byte_matches=';'.join(matches_old),exact_old_numeric_matches=';'.join(numeric_matches),max_old_mean_absolute_simultaneous_correlation=max(max_old_corr,default=None)))
   spec=np.fft.rfft(v-v.mean(0),axis=0);power=np.median(abs(spec)**2,axis=1);peak=10+int(np.argmax(power[10:7501]));h=max(1,round((30000/peak)*1164/30000))
   def pm(center,width):
    f=np.arange(len(spec));b=np.fft.irfft(spec*(abs(f-center)<=width)[:,None],n=30000,axis=0)
    p=np.exp(1j*np.angle(hilbert(b,axis=0)[3000:-3000]));q=(p.conj().T@p/len(p)).real
    return dict(margin=float(weights@(q[edges]-q[alt])),leaf=float(np.mean(q[leaf,parent])) if len(leaf) else None,order=float(np.mean(abs(p.mean(1)))))
   half=pm(peak/2,max(1,peak/2*10/582));core=pm(peak,max(1,peak*20/1164))
   for setting,lag in [('one_step',1),('period_scaled',h)]:
    rankslist=[]
    for direction,tra,tes in [('forward',v[:14000],v[-14000:]),('reverse',v[-14000:],v[:14000])]:
     q,mse=fit_scores(*scaled_design(tra,tes,lag),[.01],gram=True);rank=ranks(q[0],truth)
     rankslist.append(rank)
     np.savez_compressed(out/f'{net}-{i}-{setting}-{direction}.npz',scores=q,mse=mse,ranks=rank)
     rows.append(dict(network=net,index=i,setting=setting,direction=direction,peak_cycles=peak,lag=lag,D=float(rank.mean()),**{f'half_{k}':val for k,val in half.items()},**{f'core_{k}':val for k,val in core.items()},status='ok'))
   if i%10==0:print(net,i,peak,h,flush=True)
  write('members.csv',members);write('metrics.csv',rows)
(out/'topology.json').write_text(json.dumps(topologies,indent=2)+'\n')
(out/'inputs.json').write_text(json.dumps({str(meta):digest(meta),**{str(Path('results/IPD-142-full-feedback')/f'R{n}-adjacency.txt'):digest(Path('results/IPD-142-full-feedback')/f'R{n}-adjacency.txt') for n in range(1,21)}},indent=2)+'\n')
assert len(rows)==808 and len(members)==202
