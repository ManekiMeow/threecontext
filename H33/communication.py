"""Verify the H33 communication protocol and the fine-outcome allocations."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from sympy import Matrix, diag

from h33 import graph

ROOT = Path(__file__).parent
PARTS = (range(9), range(9, 21), range(21, 33))
MATCHING = [(13, 26), (10, 21), (9, 22), (18, 31), (15, 29), (19, 30),
            (6, 16), (5, 11), (3, 17), (1, 24), (4, 25), (2, 32)]


def check_matching(labels, adj):
    assert len({i for pair in MATCHING for i in pair}) == 24
    assert all(adj[i, j] for i, j in MATCHING)
    points = list(product(range(3), repeat=2))
    lines = [frozenset(i for i in PARTS[0] if adj[i, j]) for j in PARTS[1]]
    counts = np.zeros_like(adj, dtype=int)
    for a, b, c, d in product(range(3), repeat=4):
        if (a*d-b*c) % 3 == 0:
            continue
        for u, v in points:
            perm = [points.index(((a*x+b*y+u) % 3, (c*x+d*y+v) % 3)) for x, y in points]
            images = [lines.index(frozenset(perm[i] for i in line)) for line in lines]
            perm += [9+i for i in images] + [21+i for i in images]
            for i, j in MATCHING:
                counts[perm[i], perm[j]] += 1
    for i, j in combinations(range(len(labels)), 2):
        assert counts[i, j] == (432 // (12 if i < 9 else 4) if adj[i, j] else 0)


def deflate(gram, i):
    col = gram[:, i]
    return gram - col * col.T / gram[i, i]


def canonical_capacities(adj):
    # Squared norms 1 (points) and 12 (lines) give an integer event Gram.
    gram = Matrix(33, 33, lambda i, j: (1 if i < 9 else 12) if i == j
                  else int(adj[i, j]) * (1 if min(i, j) < 9 else 6))
    residual = gram
    columns, norms = [], []
    for i in range(33):
        if residual[i, i]:
            columns.append(residual[:, i])
            norms.append(residual[i, i])
            residual = deflate(residual, i)
    assert len(norms) == 20
    axes = Matrix.hstack(*columns)
    full = gram.row_join(axes).col_join(axes.T.row_join(diag(*norms)))
    capacities = []
    for events in PARTS:
        residual = full
        for i in events:
            residual = deflate(residual, i)
        bins = []
        for j in range(33, 53):
            if residual[j, j]:
                bins.append([F(residual[i, j]**2 / (gram[i, i]*residual[j, j])) for i in range(33)])
                residual = deflate(residual, j)
        assert len(bins) == 20 - len(events)
        capacities.append(list(zip(*bins)))
    return capacities


def certify(capacity, k, l, adj, rounded=False):
    edges = [(i, j) for i in PARTS[k] for j in PARTS[l] if adj[i, j]]
    mass = F(1, 12 if k == 0 else 4)
    bins = len(capacity[0])
    rows = np.zeros((33*bins, len(edges)*bins))
    for e, (i, j) in enumerate(edges):
        for r in range(bins):
            rows[i*bins+r, e*bins+r] = rows[j*bins+r, e*bins+r] = 1
    cap = np.asarray(capacity, dtype=float).ravel()
    equality = np.kron(np.eye(len(edges)), np.ones(bins))
    # Minimize the largest fraction of any available bin used by matched pairs.
    result = linprog(np.r_[np.zeros(len(edges)*bins), 1], A_ub=np.c_[rows, -cap],
                     b_ub=np.zeros(len(cap)), A_eq=np.c_[equality, np.zeros(len(edges))],
                     b_eq=np.full(len(edges), float(mass)), bounds=(0, None))
    assert result.success, result.message
    load = [[F(0) for _ in range(bins)] for _ in range(33)]
    for (i, j), row in zip(edges, result.x[:-1].reshape(-1, bins)):
        if rounded:
            values = [F(round(float(x)*10**9), 10**9) for x in row]
            values[int(np.argmax(row))] += mass - sum(values)
        else:
            values = [F(float(x)).limit_denominator(10**8) for x in row]
        assert min(values) >= 0 and sum(values) == mass
        for r, value in enumerate(values):
            load[i][r] += value
            load[j][r] += value
    assert all(used <= available for used_row, cap_row in zip(load, capacity)
               for used, available in zip(used_row, cap_row))
    return max(used/available for used_row, cap_row in zip(load, capacity)
               for used, available in zip(used_row, cap_row) if available)


def main():
    labels, adj, _ = graph()
    check_matching(labels, adj)
    canonical = canonical_capacities(adj)
    for filename in ('H33.npz', 'H33_alt_balanced.npz'):
        bases = np.load(ROOT / filename)['bases']
        events = np.concatenate([basis[:len(part)] for basis, part in zip(bases, PARTS)])
        for k, l in combinations(range(3), 2):
            t = 3-k-l
            estimates = (events @ bases[t, len(PARTS[t]):].T)**2
            if filename == 'H33.npz':
                capacity = canonical[t]
                assert np.max(np.abs(np.asarray(capacity, dtype=float) - estimates)) < 1e-12
            else:
                # Rigorous capacities for any ideal completion within 1e-8 of these data.
                capacity = [[max(F(0), F.from_float(p) - F(1, 10**8)) for p in row]
                            for row in estimates]
            fraction = certify(capacity, k, l, adj, rounded=filename != 'H33.npz')
            print(filename, 'paired contexts', k, l, 'verified max load', float(fraction))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable certificate checks')
    main()
