"""Forecast held-out mixed X/Y circuits by chronological Bloch rotations."""
import csv
import gzip
import hashlib
import io
import json
import math
import sys
from pathlib import Path
from statistics import mean
from ion_readout_transfer import read

root = Path(__file__).parent
refs = json.loads((root/'ion_readout_transfer.json').read_text())['rows']
phases = json.loads((root/'axis_phase_transfer.json').read_text())['files']
models = ('nominal','common','separate')


def predict(word, trig, p0, p1):
    x,y,z = 0.,0.,1.
    for gate in word:
        c,s = trig[gate]
        if gate == 'x':
            y,z = c*y-s*z,s*y+c*z
        else:
            x,z = c*x+s*z,-s*x+c*z
    return (p0+p1+(p0-p1)*z)/2


def trig(offsets):
    return {g:(math.cos(math.radians(90+d)), math.sin(math.radians(90+d)))
            for g,d in zip('xy', offsets)}


ideal = trig([0,0])
assert abs(predict('xyx', ideal, 1, 0)) < 1e-12
assert abs(predict('xxy', ideal, 1, 0)-.5) < 1e-12
runs = {}
with open(sys.argv[2], 'wb') as raw, gzip.GzipFile(fileobj=raw, filename='', mode='wb',mtime=0) as gz, io.TextIOWrapper(gz, encoding='utf-8',newline='') as stream:
    writer = csv.writer(stream)
    writer.writerow(['file','word','successes','trials',*models])
    for ref in refs:
        path = Path(sys.argv[1])/ref['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
        blocks = phases[path.name]['blocks']
        if any('relative_deg' not in blocks[g+'128'] for g in 'xy'):
            runs[path.name] = dict(missing='pure-axis phase at length 128')
            continue
        counts = read(path,515)
        def prob(w):
            k,t=counts[w]
            return k/t
        p0,p1 = prob(''), mean([prob('xx'),prob('yy')])
        delta = [blocks[g+'128']['relative_deg']/128 for g in 'xy']
        operations = (ideal,trig([mean(delta)]*2),trig(delta))
        errors = {group:[] for group in ('all','alternating','balanced')}
        for word,(k,t) in sorted(counts.items()):
            if len(word)<16 or set(word)!={'x','y'}:
                continue
            preds = [predict(word,op,p0,p1) for op in operations]
            writer.writerow([path.name,word,k,t,*preds])
            err = [abs(p-k/t) for p in preds]
            errors['all'].append(err)
            if 'xx' not in word and 'yy' not in word:
                errors['alternating'].append(err)
            if min(word.count('x'),word.count('y'))*4>=len(word):
                errors['balanced'].append(err)
        runs[path.name]=dict(offset_deg=delta,groups={
            g:dict(count=len(values),mae=dict(zip(models,map(mean,zip(*values)))))
            for g,values in errors.items()})
summary={}
for group in ('all','alternating','balanced'):
    valid=[r['groups'][group] for r in runs.values() if 'groups' in r and r['groups'][group]['count']]
    summary[group]=dict(count=sum(v['count'] for v in valid),
                        mae={m:mean(v['mae'][m] for v in valid) for m in models} if valid else {})
print(json.dumps(dict(runs=runs,summary=summary),indent=2))
