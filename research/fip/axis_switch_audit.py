"""No-fit predictions for two specified Pauli readouts under an axis switch."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from preparation_holdout import relative_matrix


def audit(archive_path):
    digest = hashlib.sha256(archive_path.read_bytes()).hexdigest()
    assert digest == "e865d4209dc36fb9f2053b4d19e418b0005f620bc1d0f918cd6a7275797461e9"
    with ZipFile(archive_path) as archive:
        file, = [name for name in archive.namelist() if '/tomographic_data_' in name and 'q3q5' in name]
        records = json.loads(archive.read(file))['process_matrices']
    reference = next(record for record in records if record['identifier'] == 'gram_matrix')
    rows, cols = reference['row_order'], reference['col_order']
    base = relative_matrix(reference, rows, cols)
    pauli = dict(I=np.eye(2), X=np.array([[0, 1], [1, 0]]),
                 Y=np.array([[0, -1j], [1j, 0]]), Z=np.diag([1, -1]))
    operators = {a+b: np.kron(x, y) for a, x in pauli.items() for b, y in pauli.items()}
    measurements = []
    for record in records:
        name = record['identifier']
        if name not in ('RZX', 'RZZ_cnot_decomp'):
            continue
        axis = 'ZX' if name == 'RZX' else 'ZZ'
        n = int(record['parameters']['repetitions'])
        unitary = np.cos(n*.25)*np.eye(4) - 1j*np.sin(n*.25)*operators[axis]
        observed = relative_matrix(record, rows, cols)
        readings = {}
        for label in ('IX', 'IZ'):
            evolved = unitary.conj().T @ operators[label] @ unitary
            weights = np.array([np.trace(operators[r] @ evolved)/4 for r in rows])
            assert np.max(np.abs(weights.imag)) < 1e-12
            prediction = weights.real @ base
            i = rows.index(label)
            readings[label] = dict(drift=float(np.sqrt(np.mean((observed[i]-base[i])**2))),
                                   model_error=float(np.sqrt(np.mean((observed[i]-prediction)**2))),
                                   predicted=prediction.tolist(), measured=observed[i].tolist())
        fixed = 'I'+axis[1]
        changing = 'IZ' if fixed == 'IX' else 'IX'
        measurements.append(dict(axis=axis, n=n, readings=readings,
                                 order_matches=readings[fixed]['drift'] < readings[changing]['drift'],
                                 within=readings[fixed]['drift'] <= .05))
    assert {(r['axis'],r['n']) for r in measurements} == {(a,n) for a in ('ZX','ZZ') for n in (1,3,5)}
    return dict(archive_sha256=digest, source=file, preparation_labels=cols, measurements=measurements)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    print(json.dumps(audit(parser.parse_args().archive), indent=2, allow_nan=False))
