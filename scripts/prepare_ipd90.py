"""Verify existing original Zenodo archives and extract frozen anchors."""
import hashlib,json,subprocess
from pathlib import Path
from src.inspect_data import digest
root=Path("data/raw/ipd90")
root.mkdir(exist_ok=False)
meta=json.loads(Path("evidence/sources/zenodo-3521009.json").read_text())
manifest={}
for n in range(1,11):
    net=f"R{n}"
    archive=Path("/Users/panic/Downloads")/f"{net}.7z"
    entry=next(x for x in meta["files"] if x["key"]==archive.name)
    h=hashlib.md5()
    with archive.open("rb") as stream:
        for chunk in iter(lambda:stream.read(1024**2),b""):h.update(chunk)
    assert "md5:"+h.hexdigest()==entry["checksum"] and archive.stat().st_size==entry["size"]
    destination=root/net
    names=[f"ST_{idx}_{rep}.dat" for idx in (5,20,95) for rep in (1,2,3)]
    subprocess.run(["7zz","x",str(archive),f"-o{destination}",*(f"-ir!{name}" for name in names)],check=True,capture_output=True)
    members={}
    for name in names:
        paths=list(destination.rglob(name));assert len(paths)==1
        members[str(paths[0])]=digest(paths[0])
    manifest[net]={"path":str(archive),"source":f"https://zenodo.org/records/3521009/files/{net}.7z",
                   "md5":h.hexdigest(),"sha256":digest(archive),"members":members}
    print(net,flush=True)
(root/"inventory.json").write_text(json.dumps(manifest,indent=2)+"\n")
