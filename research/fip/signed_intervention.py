"""Plan four reference-controlled contrasts without reading experimental outcomes."""
import json
from math import ceil, exp, log, radians, sqrt
from pathlib import Path

import numpy as np
from geometry_menu import probability


def readout(word, x_phase, y_phase):
    gates = {}
    for symbol, phase in [('x', x_phase), ('y', y_phase)]:
        axis = np.array([[0, np.exp(-1j * phase)], [np.exp(1j * phase), 0]])
        gates[symbol] = (np.eye(2) - 1j * axis) / sqrt(2)
    state = np.array([1., 0.])
    for symbol in word:
        state = gates[symbol] @ state
    return float(abs(state[0]) ** 2)


def plan(probe):
    weights = probe['weights']
    scores = []
    for degrees in [-0.3, 0, 0.3]:
        shift = radians(degrees)
        score = 0.
        for word, weight in weights.items():
            value = readout(word, 0, np.pi / 2 + shift)
            common = readout(word, shift, np.pi / 2 + shift)
            np.testing.assert_allclose(value, probability(word, 0, shift), atol=1e-13, rtol=0)
            np.testing.assert_allclose(common, probability(word, 0, 0), atol=1e-13, rtol=0)
            score += weight * (0.1 + 0.8 * value)
        scores.append(score)
    gaps = np.diff(scores)
    target = float(min(gaps))
    assert target > 0
    scale = ((sqrt(log(160)) + sqrt(log(20))) / target)**2 / 2
    norm = sum(map(abs, weights.values()))
    signed = {}
    reference = {}
    for word, weight in weights.items():
        count = scale * (1 + 1 / sqrt(2)) * norm * abs(weight)
        signed[word] = 2 * ceil(count / 2)
        reference[word] = 2 * ceil(sqrt(2) * count / 2)
    variance = sum(w*w*(1/signed[k] + 1/reference[k]) for k,w in weights.items())
    threshold = sqrt(variance * log(160) / 2)
    miss = exp(-2 * (target - threshold)**2 / variance)
    assert threshold < target and miss <= 0.05
    return dict(length=probe['length'], scores=scores, adjacent_gaps=gaps.tolist(),
                shots_per_signed_arm=signed, shots_reference=reference,
                total=2*sum(signed.values())+sum(reference.values()),
                threshold=threshold, miss_bound_per_test=miss)


if __name__ == '__main__':
    source = Path(__file__).with_name('disjoint_allocation.json')
    probes = [plan(p) for p in json.loads(source.read_text())['probes']]
    print(json.dumps(dict(probes=probes, total=sum(p['total'] for p in probes)), indent=2))
