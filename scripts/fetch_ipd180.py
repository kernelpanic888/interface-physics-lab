"""Acquire predeclared ZIP members without downloading the entire 1.5 GB file."""
import json
import struct
import sys
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

URL='https://zenodo.org/records/14146078/files/R_55.zip'
root=Path(sys.argv[1])
inventory=json.loads((root/'R55-directory.json').read_text())
selected={f'R_55/Exp_{rep}/Muestra_{index}.dat' for rep in (1,2,3) for index in (1,6,21,96,202,197,182,107)}

def get(row):
    start=row['offset']
    end=start+30+len(row['name'])+row['compressed']+512
    request=urllib.request.Request(URL,headers={'Range':f'bytes={start}-{end}'})
    with urllib.request.urlopen(request,timeout=60) as response:
        assert response.status==206
        raw=response.read(end-start+1)
    header=struct.unpack_from('<4s5H3I2H',raw)
    assert header[0]==b'PK\x03\x04'
    assert raw[30:30+header[-2]].decode()==row['name']
    k=30+header[-2]+header[-1]
    payload=zlib.decompress(raw[k:k+row['compressed']],-15)
    assert len(payload)==row['size'] and zlib.crc32(payload)==row['crc']
    key=row['name'].split('/',1)[1].replace('/','-')
    (root/(key+'.member')).write_bytes(raw[:k+row['compressed']])
    (root/key).write_bytes(payload)
    print(key,flush=True)

rows=[r for r in inventory if r['name'] in selected]
assert len(rows)==len(selected)
with ThreadPoolExecutor(max_workers=4) as executor:
    list(executor.map(get,rows))
