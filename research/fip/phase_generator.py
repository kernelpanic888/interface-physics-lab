"""Compare two phase generators on the first documented Ramsey sweep."""
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import hashlib
import json
import re
import numpy as np
from ramsey_external import probabilities, score


def errors(y, step, gap):
    degrees = np.arange(len(y)) * step
    train = (degrees // 15) % 2 == 0
    result = {}
    for key, order in [('pulse', 1), ('number', gap)]:
        phase = np.deg2rad(degrees * order)
        design = np.column_stack((np.ones(len(y)), np.cos(phase), np.sin(phase)))
        beta = np.linalg.lstsq(design[train], y[train], rcond=None)[0]
        result[key] = float(np.mean(abs(y[~train] - design[~train] @ beta)))
    result['constant'] = float(np.mean(abs(y[~train] - y[train].mean())))
    return result


def run():
    data = (Path(__file__).parent/'sources/zenodo-15797402/Ramsey.zip').read_bytes()
    assert hashlib.sha256(data).hexdigest() == '506b83ec63b0934dc813c630625402bd81070ed3529ff3c81af66c0208f0fec7'
    rows, excluded = {}, {}
    with ZipFile(BytesIO(data)) as archive:
        for name in sorted(p for p in archive.namelist() if not p.endswith('/')):
            match = re.fullmatch(r'Ramsey/(\d+)\+(\d+)/step_([12])_.*\.xlsx', name)
            if not match:
                excluded[name] = 'unrecognized path'
                continue
            n, m, step = map(int, match.groups())
            size = 360//step - 1
            try:
                y = probabilities(archive.read(name))
                if len(y) < size:
                    raise ValueError(f'only {len(y)} of {size} samples')
            except ValueError as exc:
                excluded[name] = str(exc)
                continue
            rows[name] = dict(state=f'{n}+{m}', gap=abs(n-m), used=size, unused=len(y)-size,
                              exploratory_selected_order=score(y[:size], step)['order'],
                              **errors(y[:size], step, abs(n-m)))
    return dict(rows=rows, excluded=excluded)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
