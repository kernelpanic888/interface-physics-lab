"""Frozen within-sweep prediction check for the Zenodo 15797402 Ramsey archive."""
from collections import Counter
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
from xml.etree import ElementTree
from zipfile import ZipFile

import numpy as np


def probabilities(raw):
    with ZipFile(BytesIO(raw)) as book:
        sheets = [p for p in book.namelist() if re.fullmatch(r'xl/worksheets/sheet\d+\.xml', p)]
        if len(sheets) != 1:
            raise ValueError('multiple or missing worksheets')
        cells = ElementTree.fromstring(book.read(sheets[0])).findall('.//{*}c')
    values = []
    for cell in cells:
        if cell.get('r') == 'A1' and cell.findtext('.//{*}t') == 'probability':
            continue
        if not re.fullmatch(r'A\d+', cell.get('r')) or cell.get('t', 'n') != 'n':
            raise ValueError('unexpected column or cell type')
        value = cell.findtext('{*}v')
        if value is None:
            raise ValueError('missing probability')
        values.append(float(value))
    y = np.array(values)
    if not np.all((0 <= y) & (y <= 1)):
        raise ValueError('outside probability range')
    return y


def score(y, step):
    degrees = np.arange(len(y)) * step
    train = (degrees // 15) % 2 == 0
    fits = []
    for order in range(1, 13):
        angle = np.deg2rad(degrees * order)
        design = np.column_stack((np.ones(len(y)), np.cos(angle), np.sin(angle)))
        beta = np.linalg.lstsq(design[train], y[train], rcond=None)[0]
        predictions = design @ beta
        loss = np.mean((y[train] - predictions[train]) ** 2)
        fits.append((loss, order, predictions))
    _, order, predictions = min(fits, key=lambda fit: fit[:2])
    return dict(order=order, n=len(y), mae=float(np.mean(abs(predictions[~train]-y[~train]))),
                baseline=float(np.mean(abs(y[train].mean()-y[~train]))))


def run():
    path = Path(__file__).parent/'sources/zenodo-15797402/Ramsey.zip'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == '506b83ec63b0934dc813c630625402bd81070ed3529ff3c81af66c0208f0fec7'
    rows, excluded = {}, {}
    with ZipFile(path) as archive:
        for name in sorted(archive.namelist()):
            if name.endswith('/'):
                continue
            try:
                match = re.search(r'/step_([12])_', name)
                if match is None:
                    raise ValueError('unrecognized increment')
                step = int(match[1])
                y = probabilities(archive.read(name))
                if len(y) not in [360//step-1, 360//step]:
                    raise ValueError(f'length {len(y)} at step {step}')
                rows[name] = score(y, step)
            except ValueError as exc:
                excluded[name] = str(exc)
    return dict(scored=rows, excluded=excluded)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
