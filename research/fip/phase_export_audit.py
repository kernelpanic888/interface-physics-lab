"""Audit the workbook structure and demonstrate phase-scale nonidentifiability."""
from collections import Counter
import hashlib
from io import BytesIO
import json
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import numpy as np


def audit(source):
    raw = source.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == '506b83ec63b0934dc813c630625402bd81070ed3529ff3c81af66c0208f0fec7'
    parts = Counter()
    schemas = Counter()
    with ZipFile(BytesIO(raw)) as archive:
        for name in archive.namelist():
            if name.endswith('/'):
                continue
            with ZipFile(BytesIO(archive.read(name))) as workbook:
                parts.update(workbook.namelist())
                meta = ET.fromstring(workbook.read('xl/workbook.xml'))
                sheets = meta.findall('.//{*}sheet')
                assert len(sheets) == 1
                xml = ET.fromstring(workbook.read('xl/worksheets/sheet1.xml'))
                cells = xml.findall('.//{*}c')
                columns = sorted({''.join(filter(str.isalpha, c.attrib['r'])) for c in cells})
                assert cells[0].attrib['r'] == 'A1'
                header = cells[0].findtext('.//{*}t')
                schemas[(sheets[0].get('state'), ','.join(columns), header)] += 1
    return dict(parts=dict(parts), schemas=[[*key, count] for key, count in schemas.items()])


if __name__ == '__main__':
    root = Path(__file__).parent
    result = audit(root/'sources/zenodo-15797402/Ramsey.zip')
    # Four windings in one turn and one winding in four wrapped turns
    # yield the same probabilities for every row, including a phase offset.
    nominal = np.linspace(0, 2*np.pi, 360, endpoint=False)
    wrapped = (4*nominal) % (2*np.pi)
    residual = abs(np.cos(4*nominal + .31) - np.cos(wrapped + .31)).max()
    assert residual < 1e-13
    result['synthetic_max_abs_cosine_difference'] = float(residual)
    print(json.dumps(result, indent=2))
