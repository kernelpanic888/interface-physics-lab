"""Read selected members of published split ZIPs with exact HTTP ranges and CRC."""
import csv,json,hashlib,io,re,struct,subprocess,zlib
from pathlib import Path
import numpy as np
from scipy.signal import hilbert,find_peaks
from src.inspect_data import digest
rawdir=Path('data/raw/ipd163')
out=Path('results/IPD-163-hybrid-range');out.mkdir(exist_ok=False)
indices=(0,5,10,20,35,70,105,140,210,350,525,665,700)
ranges=[];members=[];central=[];metrics=[];symbols=[]
def write(name,rows):
 if not rows:return
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def sha(b):return hashlib.sha256(b).hexdigest()
def decode_central(net,parts):
 b=(rawdir/f'{net}-tail.bin').read_bytes()
 e=b.rfind(b'PK\x05\x06')
 _,disk,cd_disk,n1,n,size,offset,comment=struct.unpack_from('<4s4H2LH',b,e)
 assert disk==cd_disk==6 and n1==n==702 and e+22+comment==len(b)
 base=parts[-1]['size']-len(b);j=offset-base;start=j
 assert b[j:j+4]==b'PK\x01\x02'
 result={}
 for k in range(n):
  x=struct.unpack_from('<4s6H3I5H2I',b,j);assert x[0]==b'PK\x01\x02'
  nl,el,cl=x[10:13];name=b[j+46:j+46+nl].decode('utf8');extra=b[j+46+nl:j+46+nl+el]
  uncomp,comp,local,dnum=x[9],x[8],x[16],x[13]
  if uncomp==0xffffffff or comp==0xffffffff or local==0xffffffff or dnum==0xffff:
   pos=0;zip64=None
   while pos<len(extra):
    tag,length=struct.unpack_from('<HH',extra,pos);pos+=4
    if tag==1:zip64=extra[pos:pos+length]
    pos+=length
   assert zip64 is not None
   pos=0
   if uncomp==0xffffffff:uncomp=struct.unpack_from('<Q',zip64,pos)[0];pos+=8
   if comp==0xffffffff:comp=struct.unpack_from('<Q',zip64,pos)[0];pos+=8
   if local==0xffffffff:local=struct.unpack_from('<Q',zip64,pos)[0];pos+=8
   if dnum==0xffff:dnum=struct.unpack_from('<I',zip64,pos)[0]
  row=dict(network=net,name=name,disk=dnum,offset=local,compressed_size=comp,uncompressed_size=uncomp,crc32=f'{x[7]:08x}',flags=x[3],method=x[4]);central.append(row)
  m=re.fullmatch(r'[^/]+/TS_(\d+)\.dat',name)
  if m:result[int(m[1])]=row
  j+=46+nl+el+cl
 assert j-start==size and set(result)==set(range(701))
 return result
def get_range(net,index,parts,disk,start,length,label):
 data=[];remaining=length;part=0
 while remaining:
  while start==parts[disk]['size']:disk+=1;start=0
  f=parts[disk];take=min(remaining,f['size']-start);assert take>0
  end=start+take-1
  dest=rawdir/f'{net}-{index}-{label}-{part}.bin';head=dest.with_suffix('.headers')
  cmd=['curl','-fsSL','--retry','2','--max-time','300','--max-filesize',str(take),'-D',str(head),'-r',f'{start}-{end}',f['links']['self'],'-o',str(dest)]
  q=subprocess.run(cmd,capture_output=True,text=True)
  status=q.returncode
  rec=dict(network=net,index=index,label=label,part=part,disk=disk,file=f['key'],start=start,end=end,expected_total=f['size'],status=status,path=str(dest),header_path=str(head),sha256=None)
  ranges.append(rec)
  if status!=0:
   write('ranges.csv',ranges)
   raise RuntimeError(f'range transfer failed: {net} {index} {label} {status} {q.stderr[-200:]}')
  headers=head.read_text();assert re.search(r'HTTP/\S+ 206\b',headers,re.I)
  expected=f'bytes {start}-{end}/{f["size"]}'
  assert any(x.strip().lower()==('content-range: '+expected).lower() for x in headers.splitlines()),(dest,headers)
  b=dest.read_bytes();assert len(b)==take
  rec['sha256']=sha(b);data.append(b);remaining-=take;start+=take;part+=1
  write('ranges.csv',ranges)
 return b''.join(data)
def advance(parts,disk,start,delta):
 start+=delta
 while start>=parts[disk]['size']:start-=parts[disk]['size'];disk+=1
 return disk,start
def load_member(net,i,x,parts):
 assert x['method']==8 and not x['flags']&1
 h=get_range(net,i,parts,x['disk'],x['offset'],256,'header')
 local=struct.unpack_from('<4s5H3I2H',h,0);assert local[0]==b'PK\x03\x04'
 nl,el=local[-2:];length=30+nl+el
 if length>len(h):h=get_range(net,i,parts,x['disk'],x['offset'],length,'header_full')
 assert h[30:30+nl].decode('utf8')==x['name'] and local[3]==x['method']
 if not x['flags']&8:
  assert local[6]==int(x['crc32'],16) and local[7]==x['compressed_size'] and local[8]==x['uncompressed_size']
 disk,start=advance(parts,x['disk'],x['offset'],length)
 comp=get_range(net,i,parts,disk,start,x['compressed_size'],'payload')
 b=zlib.decompress(comp,-15);assert len(b)==x['uncompressed_size'] and f'{zlib.crc32(b)&0xffffffff:08x}'==x['crc32']
 members.append(dict(**x,index=i,compressed_sha256=sha(comp),uncompressed_sha256=sha(b),crc_verified=1))
 write('members.csv',members)
 v=np.loadtxt(io.BytesIO(b));assert v.shape==(500000,28) and np.isfinite(v).all(),(net,i,v.shape)
 return v
def summarize(v,key):
 N=len(v);trim=N//10
 spec=np.fft.rfft(v-v.mean(0),axis=0);power=abs(spec)**2;median=np.median(power,axis=1)
 peak=10+int(np.argmax(median[10:N//4+1]));f=np.arange(len(spec))
 def pm(center,width):
  sig=(abs(f-center)<=width)
  b=np.fft.irfft(spec*sig[:,None],n=N,axis=0)
  u=np.exp(1j*np.angle(hilbert(b,axis=0)[trim:-trim]));q=(u.conj().T@u/len(u)).real;t=q[np.triu_indices(28,1)]
  return dict(order=float(np.mean(abs(u.mean(1)))),cos=float(t.mean()),negative_fraction=float(np.mean(t<0)),power=float(power[sig].sum()))
 half=pm(peak/2,max(1,peak/2*10/582));core=pm(peak,max(1,peak*20/1164))
 r=dict(**key,samples=N,peak_cycles=peak,half_to_core_power=half['power']/core['power'],**{'half_'+k:v for k,v in half.items()},**{'core_'+k:v for k,v in core.items()})
 del spec,power
 error=np.sort(v,axis=1)@(2*np.arange(28)-27)/(28*27/2)/np.ptp(v)
 r['mean_error']=float(error.mean())
 for t in (.01,.02,.05):
  b=error>t;r[f'IS_{t}']=float(.5*np.mean(b[1:]!=b[:-1]));r[f'coherent_{t}']=float(np.mean(~b))
 values={size:[] for size in (50,100,200)};lags={1:[],2:[]}
 for ch in range(28):
  y=v[:,ch];pks,_=find_peaks(y,distance=max(1,int(.6*N/peak)),prominence=.2*y.std());pks=pks[(pks>=trim)&(pks<N-trim)];h=y[pks]
  for lag in (1,2):
   if len(h)>lag+1 and min(h[:-lag].std(),h[lag:].std())>1e-12:lags[lag].append(float(np.corrcoef(h[:-lag],h[lag:])[0,1]))
  for size in values:
   n=len(h)//size;status='ok';rate=None;s=[]
   if n<2:status='short'
   elif h.min()<0 or h.max()<=0:status='nonpositive'
   else:
    bins=np.minimum((h[:n*size]/h.max()*6).astype(int),5).reshape(n,size)
    s=[int(np.sum(np.bincount(b,minlength=6)>2)) for b in bins]
    rate=float(np.mean(np.diff(s)!=0));values[size].append(rate)
   symbols.append(dict(**key,channel=ch,peak_count=len(h),window=size,symbols=';'.join(map(str,s)),rate=rate,status=status))
 for size,vals in values.items():r[f'CI_{size}']=float(np.mean(vals)) if vals else None;r[f'valid_{size}']=len(vals)
 for lag,vals in lags.items():r[f'peak_lag{lag}']=float(np.median(vals)) if vals else None
 return r
def main():
 for net,id in [('Random',17451096),('SW',17451530)]:
  d=json.loads(Path(f'evidence/sources/zenodo-2026-intermittency/{id}.json').read_text())
  files={x['key']:x for x in d['files']};parts=[files[f'{net}.z{i:02}'] for i in range(1,7)]+[files[net+'.zip']]
  m=decode_central(net,parts);write('central.csv',central)
  for i in indices:
   v=load_member(net,i,m[i],parts)
   metrics.append(summarize(v,dict(domain='hybrid',network=net,index=i,repeat=0)))
   write('metrics.csv',metrics);write('symbols.csv',symbols)
   print(net,i,metrics[-1]['peak_cycles'],metrics[-1]['core_order'],flush=True)
 assert len(members)==len(metrics)==26 and len(central)==1404
 (out/'tail-inputs.json').write_text(json.dumps({str(p):digest(p) for p in rawdir.glob('*-tail.*')},indent=2)+'\n')
if __name__=='__main__':main()
