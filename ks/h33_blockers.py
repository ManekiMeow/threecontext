"""Exact dimension-20 H33 example for the blocker classification in RESULTS.md §5.19.

The rows below are unnormalised rays. Their integer inner products use a
positive diagonal metric, so zero tests, bases and colourings are exact.
"""
from itertools import combinations, product
from math import gcd

import networkx as nx
import numpy as np
import sympy as sp

from fourbasis import all_bases
from h33model import K, dot, pts


# Four class sums, eight real chi coordinates, eight real epsilon coordinates.
# In each coefficient plane (-2,0), (1,1), (1,-1) form a trine for diag(1,3).
METRIC = np.array([8] * 4 + [1, 3] * 4 + [3, 9] * 4, dtype=object)
TRINE = [(-2, 0), (1, 1), (1, -1)]
DIM = len(METRIC)


def inner(x, y):
    return (x * METRIC) @ y


def primitive(v):
    return v // gcd(*v)


def mix(rows):
    """Reflect an orthogonal family in a hyperplane to give a second basis of its span."""
    normal = sum((j + 1) * row for j, row in enumerate(rows))
    return [primitive(inner(normal, normal) * row - 2 * inner(normal, row) * normal)
            for row in rows]


def example():
    axes = np.eye(DIM, dtype=object)
    u, chi, eps = axes[:4], axes[4:12], axes[12:]
    psi = sum(u)
    points = []
    b_lines, c_lines = [], []
    for p in pts:
        ray = psi.copy()
        for i, normal in enumerate(K):
            j = 2 * i
            t, v = TRINE[dot(normal, p)]
            ray += 4 * (t * chi[j] + v * chi[j + 1])
        points.append(ray)
    for i in range(4):
        j = 2 * i
        for t, v in TRINE:
            x = t * chi[j] + v * chi[j + 1]
            z = t * eps[j] + v * eps[j + 1]
            b_lines.append(u[i] + x + z)
            c_lines.append(u[i] + x - z)

    beta = list(3 * chi - eps)
    gamma = list(3 * chi + eps)
    r_basis = [u[0] + u[1] - u[2] - u[3], u[0] - u[1] + u[2] - u[3],
               u[0] - u[1] - u[2] + u[3]]
    a_selected = mix(r_basis + list(eps[6:]))
    a_added = a_selected + list(eps[:6])

    # Eleven old rays in five independent replacements. Every block mixes covers.
    blocks = [[beta[0], gamma[1]], [a_selected[0], beta[2]],
              [a_selected[1], gamma[3]], [a_selected[2], beta[4]],
              [a_selected[3], a_selected[4], gamma[5]]]
    y = [psi] + [v for block in blocks for v in mix(block)]
    # The eight remaining rays are the perpendicular directions in the tail.
    for j in (0, 2, 4):
        y += [chi[j] + eps[j], chi[j + 1] - eps[j + 1]]
    y += list(chi[6:])
    bases = [points + a_added, b_lines + beta, c_lines + gamma, y]
    return np.array([v for basis in bases for v in basis], dtype=object), blocks


def verify():
    rays, blocks = example()
    gram = (rays * METRIC) @ rays.T
    assert gram.shape == (80, 80)
    for k in range(4):
        for i, j in combinations(range(k * DIM, (k + 1) * DIM), 2):
            assert gram[i, j] == 0
    graph = nx.empty_graph(len(rays))
    for i, j in combinations(range(len(rays)), 2):
        assert gram[i, j] ** 2 < gram[i, i] * gram[j, j]  # disjoint covers
        if gram[i, j] == 0:
            graph.add_edge(i, j)

    # Check the H33 event Gram, including the phase of each positive overlap.
    for a, p in enumerate(pts):
        for i, normal in enumerate(K):
            for j in range(3):
                offset = 3 * i + j
                for line in (20 + offset, 40 + offset):
                    target = gram[a, a] * gram[line, line] if dot(normal, p) == j else 0
                    assert gram[a, line] >= 0 and 12 * gram[a, line] ** 2 == target
    parallel = []
    for b, c in product(range(20, 32), range(40, 52)):
        i, j = b - 20, c - 40
        if i // 3 == j // 3 and i != j:
            assert gram[b, c] > 0 and 4 * gram[b, c] ** 2 == gram[b, b] * gram[c, c]
            parallel.append((b, c))
        else:
            assert gram[b, c] == 0
    positive = {r for r in range(60) if gram[60, r] != 0}
    assert positive == set(range(9)) | set(range(20, 32)) | set(range(40, 52))
    # Neither the point basis nor the fourth basis has a ray in R, the subspace
    # of the four class sums orthogonal to psi (the earlier sufficient test).
    assert all(any(v[4:]) for v in [*rays[:20], *rays[61:]])
    added = sorted(set(range(60)) - positive)
    rows = sp.Matrix(rays[added].tolist())
    weights = sp.diag(*(sp.Rational(4, gram[j, j]) for j in added))
    four_times_frame = rows.T * weights * rows * sp.diag(*METRIC)
    assert four_times_frame == sp.diag(4 * sp.eye(4) - sp.ones(4), 6 * sp.eye(16))

    # Obtain all bases from the orthogonality graph, independently of the switches.
    contained = all_bases(graph, DIM)
    through_psi = {basis for basis in contained if 60 in basis}
    index = {tuple(v): j for j, v in enumerate(rays)}
    fixed = {60} | set(range(72, 80))
    choices = []
    start = 61
    for block in blocks:
        old = {index[tuple(v)] for v in block}
        new = set(range(start, start + len(block)))
        choices.append((new, old))
        start += len(block)
    expected = {frozenset(fixed.union(*selection)) for selection in product(*choices)}
    assert expected == through_psi and len(expected) == 32
    maximal = frozenset(fixed.union(*(old for new, old in choices)))
    assert len(maximal & set(range(60, 80))) == 9

    # Compare hitting the one maximal replacement with hitting *every* contained basis.
    single_switches = [frozenset((set(range(60, 80)) - new) | old) for new, old in choices]
    missed = set()
    good_counts, blocked_counts = [], []
    for b, c in parallel:
        good = blocked = 0
        for a, y in product(range(20), range(60, 80)):
            t = {a, b, c, y}
            if any(graph.has_edge(i, j) for i, j in combinations(t, 2)):
                continue
            hits_all = all(t & basis for basis in contained)
            assert hits_all == bool(t & maximal)
            if hits_all:
                good += 1
            else:
                blocked += 1
                missed.update(i for i, basis in enumerate(single_switches) if not t & basis)
        good_counts.append(good)
        blocked_counts.append(blocked)
    assert len(good_counts) == 24 and min(good_counts) > 0
    assert missed == set(range(5))
    print(f"{len(contained)} contained bases, {len(through_psi)} through psi, {len(choices)} switches.")
    print(f"Parallel pairs: {sum(good_counts)} colouring K4s, {sum(blocked_counts)} blocked K4s.")
    print(f"Colourings per pair: {min(good_counts)} to {max(good_counts)}. Each switch blocks a K4.")


if __name__ == "__main__":
    verify()
