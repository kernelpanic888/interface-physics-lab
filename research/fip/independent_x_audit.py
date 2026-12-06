"""Evaluate axis-preserving and axis-reversing predictions from raw binary counts."""
import argparse
from collections import Counter
import hashlib
import json
from math import sqrt
from pathlib import Path
from statistics import mean
from zipfile import ZipFile


def run(path):
    results = []
    jobs = set()
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        for name in sorted(archive.namelist()):
            if not name.endswith('/process_tomography_raw.json'):
                continue
            folder = name.rsplit('/', 1)[0]
            log = archive.read(folder+'/trace_log.txt').decode().splitlines()
            assert 'backend: IBM Quantum hardware' in log
            backend, = [line.split(': ')[1] for line in log if line.startswith('IBM backend name:')]
            rows = {}
            shot_count = 0
            identifiers = set()
            for circuit in json.loads(archive.read(name)):
                m, = circuit['metadata']['m_idx']
                p, = circuit['metadata']['p_idx']
                identifiers.add(circuit['job_id'])
                counts = Counter(circuit['counts'])
                assert Counter(circuit['memory']) == counts
                shots = circuit['shots']
                assert shots == sum(counts.values()) and set(counts) <= {'0','1'}
                assert (p,m) not in rows
                rows[p,m] = (counts['0'] - counts['1'])/shots
                shot_count += shots
            assert set(rows) == {(p,m) for p in range(4) for m in range(3)}
            assert jobs.isdisjoint(identifiers)
            jobs.update(identifiers)
            signed = dict(X=rows[2,1], Y=rows[3,2], Zplus=rows[0,0], Zminus=rows[1,0])
            errors = dict(X=abs(signed['X']-1), Y=abs(signed['Y']+1),
                          Z=sqrt(mean([(signed['Zplus']+1)**2,(signed['Zminus']-1)**2])))
            results.append(dict(run=folder.split('/')[-1], backend=backend, jobs=sorted(identifiers),
                                shots=shot_count, expectations=signed, rms=errors,
                                passes_x=errors['X'] <= .05 + 1e-14))
    return dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(), runs=results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    print(json.dumps(run(parser.parse_args().archive),indent=2))
