"""Retrieve all prespecified endpoint records from four independent resistance archives."""
import json
import re
import struct
import sys
import urllib.request
import zlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

root=Path(sys.argv[1])
root.mkdir(exist_ok=True)

def get(url, range_spec):
    request=urllib.request.Request(url,headers={'Range':range_spec})
    with urllib.request.urlopen(request,timeout=45) as response:
        assert response.status==206
        return response.read()

def fetch(resistance):
    url=f'https://zenodo.org/records/14146078/files/R_{resistance}.zip'
    folder=root/f'R{resistance}'
    folder.mkdir(exist_ok=True)
    tail=get(url,'bytes=-131072')
    (folder/'tail.bin').write_bytes(tail)
    pos=tail.rfind(b'PK\x05\x06')
    e=struct.unpack_from('<4s4H2LH',tail,pos)
    q=pos-e[-3]
    assert q>=0
    rows=[]
    while tail[q:q+4]==b'PK\x01\x02':
        f=struct.unpack_from('<4s6H3I5H2I',tail,q)
        nl,xl,cl=f[10:13]
        name=tail[q+46:q+46+nl].decode()
        q+=46+nl+xl+cl
        rows.append(dict(name=name,offset=f[-1],compressed=f[8],size=f[9],crc=f[7]))
    assert len(rows)==e[4]
    (folder/'inventory.json').write_text(json.dumps(rows,indent=2))
    for row in rows:
        match=re.search(r'/Exp_(\d+)/Muestra_(1|202)\.dat$',row['name'])
        if not match:continue
        start=row['offset']
        end=start+30+len(row['name'])+row['compressed']+512
        raw=get(url,f'bytes={start}-{end}')
        h=struct.unpack_from('<4s5H3I2H',raw)
        assert h[0]==b'PK\x03\x04' and raw[30:30+h[-2]].decode()==row['name']
        k=30+h[-2]+h[-1]
        b=zlib.decompress(raw[k:k+row['compressed']],-15)
        assert len(b)==row['size'] and zlib.crc32(b)==row['crc']
        key=f'Exp_{match[1]}-Muestra_{match[2]}.dat'
        (folder/key).write_bytes(b)
        (folder/(key+'.member')).write_bytes(raw[:k+row['compressed']])
        print(resistance,key,flush=True)
with ThreadPoolExecutor(max_workers=4) as pool:
    list(pool.map(fetch,[60,65,70,75]))
