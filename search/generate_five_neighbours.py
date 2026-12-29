"""Generate candidate matrices for five_neighbours.py."""
import json
from pathlib import Path

import cvxpy as cp
import numpy as np

from five_neighbours import patterns, blocks, allowed, check


def propose(pattern):
    h = cp.Variable((11, 11), symmetric=True)
    conditions = [h[np.ix_(s, s)] >> 0.00002*np.eye(len(s)) for s in blocks(pattern)]
    for i, mask in enumerate(pattern, 1):
        a, *tail = allowed(mask)
        conditions.extend(h[i, j] == h[i, a] for j in tail)
        conditions.append(h[i, i]+2*h[0, i]+2*h[i, a] <= -1.0001)
    cost = sum(cp.pos(h[j, j]+2*h[0, j]) for j in range(6, 11)) + 9*h[0, 0]
    cp.Problem(cp.Minimize(cost), conditions).solve(solver='CLARABEL')
    matrix = np.rint(h.value*10**6).astype(int).tolist()
    print(pattern, check(pattern, matrix), flush=True)
    return matrix


if __name__ == '__main__':
    out = [propose(pattern) for pattern in patterns()]
    Path(__file__).with_name('five_neighbours.json').write_text('[\n' + ',\n'.join(json.dumps(m) for m in out) + '\n]\n')
