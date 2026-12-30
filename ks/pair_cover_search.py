"""Optional search for pair_cover.md, requiring NumPy and SciPy.
Run python ks/pair_cover_search.py FRESH_OUTPUT.json from the repository root.
"""

from route_b_examples import graph8, graph16
from itertools import combinations
from pair_cover import verify
from pathlib import Path
import sys
from fractions import Fraction as F
import math, json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def independent(H, R, P):
    yield R
    while P:
        z = min(P)
        P.remove(z)
        yield from independent(H, R | {z}, P - H[z])


def search(graph):
    H, P = graph()
    V = sorted(H)
    E = {
        (x, y): i
        for i, (x, y) in enumerate((a, b) for a in V for b in sorted(H[a]) if a < b)
    }
    A = [
        r
        for r in independent(H, frozenset(), set(V))
        if not any(r.isdisjoint(H[x]) for x in set(V) - r)
    ]
    C = [r for r in A if len(r) == 8]
    M = []
    irow = []
    icol = []
    val = []
    rhs = []

    def put(data, terms, d, b):
        t = len(rhs)
        rhs.append(b)
        M.append(data)
        for a, X, Y in terms:
            for x in X:
                for y in Y & H[x]:
                    irow.append(t)
                    icol.append(E[min(x, y), max(x, y)])
                    val.append(a)
        if d:
            irow.append(t)
            icol.append(len(E))
            val.append(-d)

    for r in A:
        for x in sorted(set(V) - r):
            put(["b", x, sorted(r)], [(1, [x], r)], 0, 1)
        for c in C:
            put(["d", sorted(r), sorted(c)], [(-1, r, c)], 1, -len(r - c))
    for x in V:
        for y in independent(H, frozenset(), set(H[x])):
            if not y:
                continue
            common = H[x] & set.union(*(H[z] for z in y))
            avail = [w for w in C if x not in w and w.isdisjoint(y)]
            for b, c in combinations(avail, 2):
                if b & c & common:
                    continue
                if any((H[u] & common & c) for u in common & b):
                    continue
                put(
                    ["p", x, sorted(y), sorted(b), sorted(c)],
                    [(9, [x], y), (4, y | {x}, b), (4, y | {x}, c)],
                    0,
                    1 + 8 * (1 + len(y)),
                )
    J = coo_matrix((val, (irow, icol)), shape=(len(rhs), len(E) + 1)).tocsr()
    print(J.shape, flush=True)
    result = linprog([0] * len(E) + [1], A_ub=J, b_ub=rhs)
    out = [
        (F(-a).limit_denominator(10**7), d)
        for a, d in zip(result.ineqlin.marginals, M)
        if a < -1e-8
    ]
    lcm = math.lcm(*(x.denominator for x, d in out))
    print(result.fun, F(result.fun).limit_denominator(10000), lcm, len(out), flush=True)
    return [[int(q * lcm), *d] for q, d in out]


if __name__ == "__main__":
    data = []
    for graph in (graph8, graph16):
        rows = search(graph)
        print(verify(graph()[0], rows))
        data.append(rows)
    with Path(sys.argv[1]).open("x") as f:
        f.write(
            "[\n"
            + ",\n".join(
                "[\n" + ",\n".join(map(json.dumps, rows)) + "\n]" for rows in data
            )
            + "\n]\n"
        )
