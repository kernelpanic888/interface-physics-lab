"""Reproduce the conditional orientation and sampling checks of FIP-88."""
import json
import math
from pathlib import Path

root = Path(__file__).parent
scan = json.loads((root / "mirror_scan.json").read_text())
crossing = scan["crossing"]
rows = scan["rows"]
anchor = rows[0]
# Each of the 512 independent terms in a difference has range 2/256.
width = math.sqrt(4 * math.log(2 * len(rows) / .05) / 256)
sign = lambda x: (x > 0) - (x < 0)
orientation = sign(anchor["contrast"]) * sign(anchor["command"] - crossing)
checks = []
for r in rows[1::2]:
    predicted = orientation * sign(r["command"] - crossing)
    checks.append(dict(command=r["command"], measured=r["contrast"], predicted=predicted,
                       agrees=predicted == sign(r["contrast"]),
                       excludes_zero=abs(r["contrast"]) > width))
# Positive common scaling and an increasing cubic sensor preserve ordinal contrasts.
for n in (1, 2, 3, 4, 8):
    for eps in (-.11, -.02, .02, .11):
        phi = .9
        plus = math.cos(phi + n*(math.pi+eps))
        minus = math.cos(phi - n*(math.pi+eps))
        difference = plus-minus
        expected = -2 * (-1)**n * math.sin(phi) * math.sin(n*eps)
        assert abs(difference-expected) < 1e-13
        assert sign((.7*plus)**3-(.7*minus)**3) == sign(difference)
assert math.sin(.9*math.pi)*math.sin(1.1*math.pi) < 0
print(json.dumps(dict(width=width, anchor=anchor["command"],
                      anchor_contrast=anchor["contrast"], orientation=orientation,
                      tests=checks), indent=2))
