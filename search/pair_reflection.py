"""Exact checks for exclusions/14-pair-reflection.md (requires NetworkX and SymPy).

Run from the repository root with python search/pair_reflection.py.
The only catalogue input is the published graph6 list from Theorem 3.27.
"""
import hashlib
import json
from pathlib import Path

import networkx as nx
from sympy import Rational, eye, ones, zeros

HERE = Path(__file__).resolve().parent
CATALOG = HERE / "uniform30_cubic_results" / "cubic_pairs.g6"
SHA256 = "30d64519291628d4e5fe05590fc41c78cfef2a1344c3acca7409c625985ae195"


def inverse_shift(sign):
    """(SS^T/4 + 2I)^(-1), with exact rational entries."""
    return 4 * (sign * sign.T + 8 * eye(sign.rows)).inv(method="DM")


def nine_smallest(matrix):
    diagonal = list(matrix.diagonal())
    return sum(diagonal) - max(diagonal)


def verify_cubic():
    raw = CATALOG.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("unexpected cubic catalogue")
    lines = raw.splitlines()
    if len(lines) != 1165 or len(set(lines)) != len(lines):
        raise ValueError("catalogue count or duplicates")
    equal = []
    first_strict = None
    for index, line in enumerate(lines):
        graph = nx.from_graph6_bytes(line)
        if (len(graph) != 20 or any(d != 3 for _, d in graph.degree())
                or any(not (u < 10 <= v) for u, v in graph.edges())):
            raise ValueError(f"invalid bicoloured cubic graph {index}")
        sign = ones(10)
        for u, v in graph.edges():
            sign[u, v-10] = -1
        score = sum(nine_smallest(inverse_shift(s)) for s in (sign, sign.T))
        if score < Rational(9, 2):
            raise ValueError(f"pair {index} escapes the bound: {score}")
        if score == Rational(9, 2):
            equal.append(index)
            m = sign * sign.T / 4
            if (m - eye(10)) * (m - 4 * eye(10)) != zeros(10):
                raise ValueError(f"unexpected equality spectrum at {index}")
        elif first_strict is None or score < first_strict:
            first_strict = score
    if equal != [402, 407] or first_strict != Rational(24269, 5346):
        raise ValueError("unexpected boundary cases")
    print(f"Cubic pairs: {len(lines)-len(equal)} strict, minimum strict {first_strict}, "
          f"equality at zero-based indices {equal}")


def majorant(sign):
    """2 R(SS^T/4), a positive definite rational majorant of (SS^T)^(1/2)."""
    return (sign * sign.T / 4 + 11 * eye(sign.rows)) / 3 - 6 * inverse_shift(sign)


def affine_cost(gram, indices):
    """Minimum squared norm of an affine combination of the indicated rows."""
    if not indices:
        raise ValueError("a positive event has neighbours in each other context")
    return 1 / sum(gram.extract(indices, indices).inv(method="DM"))


def triple_bound(adjacency):
    """Upper bound on the left side of the cyclic inequality. Must be at least 18."""
    if (adjacency.shape != (30, 30) or adjacency != adjacency.T
            or set(adjacency) - {0, 1} or (adjacency**3).trace() != 0):
        raise ValueError("expected a triangle-free graph on 30 vertices")
    parts = [list(range(i, i+10)) for i in (0, 10, 20)]
    if any(adjacency.extract(x, x) != zeros(10) for x in parts):
        raise ValueError("invalid contexts")
    coefficients = [0] * 30
    for i in range(3):
        a, b, c = parts[i:] + parts[:i]
        sign = ones(10) - 2 * adjacency.extract(a, b)
        for x, gram in ((a, majorant(sign)), (b, majorant(sign.T))):
            for j, v in enumerate(x):
                coefficients[v] += gram[j, j]
            for z in c:
                indices = [j for j, v in enumerate(x) if adjacency[z, v]]
                coefficients[z] += 1 - affine_cost(gram, indices)
    return sum(sum(sorted(coefficients[v] for v in x)[1:]) for x in parts) / 9


def check_example():
    data = json.loads((HERE / "best30_support.json").read_text())
    adjacency = zeros(30)
    for u, v in data["edges"]:
        adjacency[u, v] = adjacency[v, u] = 1
    bound = triple_bound(adjacency)
    if not Rational(17881, 1000) < bound < Rational(17882, 1000):
        raise ValueError(f"unexpected cyclic bound {bound}")
    print("best30_support: exact cyclic upper bound in (17.881, 17.882), below 18")


if __name__ == "__main__":
    verify_cubic()
    check_example()
