"""Plan FIP-58 repeat counts with the same independent-shot Hoeffding bound."""
import json
from math import isclose, log, sqrt
from pathlib import Path

root = Path(__file__).resolve().parent
def read(name):
    return json.loads((root / name).read_text())

archive = read("continuous_opposition.json")
counts = read("empirical_composition_result.json")["counts"]
initial = {prep + suffix for prep in read("fingerprint_forecast.json")["preps"]
           for suffix in ("", "x", "y")}
terms = {word: weight**2 / counts[word][1] for word, weight in archive["weights"].items()}
baseline = sum(term for word, term in terms.items() if word in initial)
targets = sum(term for word, term in terms.items() if word not in initial)
def radius(initial_factor, target_factor):
    return sqrt(log(40) / 2 * (baseline / initial_factor + targets / target_factor))

estimate = archive["summary"]["projected"]
assert isclose(radius(1, 1), archive["summary"]["interval"][1] - estimate)
margin = 0.05 - abs(estimate)
factor = None
if margin > radius(float("inf"), 1):
    factor = 1
    while radius(factor, 1) >= margin:
        factor += 1
shots = sum(counts[w][1] for w in initial.intersection(terms))
result = dict(initial_circuits=len(initial.intersection(terms)), circuits=len(terms),
              initial_share_of_squared_radius=baseline/(baseline+targets),
              initial_shots=shots, projected_change=estimate,
              radii={m: dict(initial_only=radius(m, 1), all=radius(m, m)) for m in (1, 2, 4, 8)},
              minimum_initial_multiplier=factor,
              extra_initial_shots=(factor-1)*shots if factor else None)
(root / "precision_design.json").write_text(json.dumps(result, indent=2) + "\n")
print(result)
