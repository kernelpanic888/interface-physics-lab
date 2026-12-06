"""Observed expectation contrasts implied by pi-X covariance."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
from statistics import median
from zipfile import ZipFile


def run(path):
    previous=json.loads(Path(__file__).with_name('independent_x_audit.json').read_text())
    assert hashlib.sha256(path.read_bytes()).hexdigest()==previous['sha256']
    references={r['run']:r for r in previous['runs']}
    results=[]
    with ZipFile(path) as archive:
        for name in sorted(p for p in archive.namelist() if p.endswith('/process_tomography_raw.json')):
            label=name.split('/')[-2]
            expected=references[label]
            values={}
            for circuit in json.loads(archive.read(name)):
                p,=circuit['metadata']['p_idx']
                m,=circuit['metadata']['m_idx']
                assert circuit['job_id'] in expected['jobs']
                counts=Counter(circuit['memory'])
                assert counts==Counter(circuit['counts']) and sum(counts.values())==circuit['shots']==10000
                assert (p,m) not in values
                values[p,m]=(counts['0']-counts['1'])/10000
            assert len(values)==12 and values[2,1]==expected['expectations']['X']
            residuals=[values[2,2], values[2,0], (values[0,1]-values[1,1])/2,
                       (values[0,2]+values[1,2])/2,(values[0,0]+values[1,0])/2]
            passes=[abs(x)<=.05+1e-14 for x in residuals]
            results.append(dict(run=label,residuals=residuals,passes=passes,both=all(passes[:2]),
                                all_paired=all(passes[2:]),control=abs(values[2,1])<=.05))
    assert {r['run'] for r in results}==set(references)
    summary=[]
    for i in range(5):
        vals=[r['residuals'][i] for r in results]
        summary.append(dict(passes=sum(r['passes'][i] for r in results),median_signed=median(vals),
                            median_absolute=median(map(abs,vals)),max_absolute=max(map(abs,vals))))
    return dict(order=['Y(+X)','Z(+X)','half X difference','half Y sum','half Z sum'],summary=summary,
                counts={k:sum(r[k] for r in results) for k in ('both','all_paired','control')},runs=results)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('archive',type=Path)
    print(json.dumps(run(p.parse_args().archive),indent=2))
