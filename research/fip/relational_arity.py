"""Enumerate tuple orbits and exact stabilizers on the six FIP-56 labels."""
import json
from itertools import permutations, product
from pathlib import Path

root = Path(__file__).resolve().parent
def read(name):
    return json.loads((root / name).read_text())

opposite = read("fingerprint_forecast.json")["opposites"]
maps = read("empirical_composition_forecast.json")["maps"]
labels = tuple(range(len(opposite)))
allowed = {p for p in permutations(labels)
           if all(p[opposite[i]] == opposite[p[i]] for i in labels)}

def apply(p, points):
    return tuple(p[i] for i in points)

group = {labels}
pending = [labels]
while pending:
    current = pending.pop()
    for gate in maps.values():
        successor = apply(gate, current)
        if successor not in group:
            group.add(successor)
            pending.append(successor)
assert group <= allowed

def partition(perms, arity):
    unseen = set(product(labels, repeat=arity))
    orbits = set()
    while unseen:
        seed = min(unseen)
        orbit = frozenset(apply(p, seed) for p in perms)
        unseen -= orbit
        orbits.add(orbit)
    return orbits

rows = []
for arity in (1, 2, 3):
    large, small = partition(allowed, arity), partition(group, arity)
    splits = []
    for orbit in sorted(large - small, key=min):
        seed = min(orbit)
        relation = {apply(p, seed) for p in group}
        stabilizer = {p for p in allowed if all(apply(p, t) in relation for t in relation)}
        splits.append(dict(seed=seed, full_size=len(orbit), subgroup_size=len(relation),
                           stabilizer_equals_measured=stabilizer == group))
    rows.append(dict(arity=arity, full=len(large), measured=len(small), splits=splits))
result = dict(full_group=len(allowed), measured_group=len(group), partitions=rows)
print(json.dumps(result, indent=2))
