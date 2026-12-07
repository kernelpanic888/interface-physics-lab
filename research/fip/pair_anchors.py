"""Audit exact anchor words and compare the predeclared pair-period fits."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from pair_frequency import prior, receipt, refs, score
from ion_readout_transfer import read

files = {}
for ref in refs:
    name = ref['file']
    path = Path(sys.argv[1])/name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ref['sha256']
    counts = read(path, 515)
    result = dict(three_available='xy'*3 in counts, zero_available='' in counts)
    files[name] = result
    if 'missing' in prior[name]:
        result['missing'] = prior[name]['missing']
        if name.startswith('2014_04'):
            april_words = [dict(word=w) for w in counts if len(w)>80 and set(w)=={'x','y'}]
            result['exploratory_april'] = {
                label: score(counts, sorted(extra+[5,9,17,33]), 90., april_words)
                for label,extra in [('base',[]),('zero',[0]),('three',[3]),('both',[0,3])]
            }
        continue
    base = [4,8,16,32]
    held = [r for r in receipt if r['file']==name]
    theta = 90 + np.mean(prior[name]['offset_deg'])
    for label, extra in [('unanchored',[]),('zero',[0]),('three',[3]),('both',[0,3])]:
        lengths = sorted(extra+base)
        if not all('xy'*k in counts for k in lengths):
            continue
        fit = score(counts, lengths, theta, held)
        # Exact nominal cosines; floating trigonometry can spuriously inflate rank.
        fit['rank_at_nominal'] = 1 + int(len({k%3==0 for k in lengths})>1)
        result[label] = fit
summary = {}
for label in ('unanchored','zero','three','both'):
    available = [f[label] for f in files.values() if label in f]
    if available:
        summary[label] = {g:np.mean([f['groups'][g]['mae'] for f in available],axis=0).tolist()
                          for g in ('all','alternating','other')}
print(json.dumps(dict(files=files,summary=summary),indent=2,allow_nan=False))
