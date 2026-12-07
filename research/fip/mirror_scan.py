"""Reproduce the FIP-86 alternating-setting test from the published vector markers."""
import hashlib
import json
import statistics
import sys
from pathlib import Path
import fitz

path = Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest() == "05e96e4e869874a97103afc86248fc4b50af0b97e1bd510010e10090b781a38b"
page = fitz.open(path)[45]
series = {}
for branch, items in [('orange', 8), ('teal', 4)]:
    points = []
    for shape in page.get_drawings():
        color = shape['fill']
        box = shape['rect']
        if not (color and .48 < color[1] < .54 and len(shape['items']) == items
                and 348 < box.x0 < 520 and box.y1 < 190):
            continue
        x, y = (box.x0+box.x1)/2, (box.y0+box.y1)/2
        points.append((x, y))
    series[branch] = sorted(points)
assert len(series['orange']) == len(series['teal']) == 21
rows = []
for (x,y), (u,v) in zip(series['orange'], series['teal']):
    assert abs(x-u) < .02
    a = round((x-434.20)*.02/52.035, 4)
    rows.append(dict(command=a, orange_xy=[x,y], teal_xy=[u,v],
                     contrast=(v-y)/47.115))
training, test = rows[::2], rows[1::2]
xs = [r['command'] for r in training]
ys = [r['contrast'] for r in training]
mx,my = statistics.mean(xs),statistics.mean(ys)
slope = sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
crossing = mx-my/slope
for r in test:
    r['prediction'] = slope*(r['command']-crossing)
print(json.dumps(dict(rows=rows, crossing=crossing,
    correct=sum(r['prediction']*r['contrast']>0 for r in test),
    mae=statistics.mean(abs(r['prediction']-r['contrast']) for r in test),
    baseline_mae=statistics.mean(abs(my-r['contrast']) for r in test)), indent=2))
