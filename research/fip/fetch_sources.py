"""Retrieve exact versioned public sources, never execute third-party code."""
from pathlib import Path
import json,hashlib,urllib.request
root=Path(__file__).parent
for f in json.loads((root/'source-manifest.json').read_text()):
    p=root/f['path'];p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():
        if 'url' in f:
            b=urllib.request.urlopen(f['url'],timeout=120).read()
        else:
            import pymupdf
            with pymupdf.open(root/f['derived_from']) as d:b=d.extract_image(f['pdf_xref'])['image']
        assert len(b)==f['bytes'] and hashlib.sha256(b).hexdigest()==f['sha256'],f['path']
        p.write_bytes(b)
    assert p.stat().st_size==f['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==f['sha256'],f['path']
    print(f['path'], 'verified')
