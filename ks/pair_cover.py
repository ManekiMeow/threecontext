"""Verify the two Route B lower bounds in pair_cover.md by integer addition."""

from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from route_b_examples import graph8, graph16


def verify(H, certificate):
    # Rows have form sum_e c[e] p[e] - D delta <= rhs.
    c = Counter()
    D = rhs = 0

    def clique(labels):
        a = set(labels)
        assert a and a <= set(H) and len(a) == len(labels)
        assert all(y not in H[x] for x, y in combinations(a, 2))
        return a

    def add(t, X, Y):
        for x in X:
            for y in Y & H[x]:
                c[tuple(sorted((x, y)))] += t

    for t, tag, left, right, *rest in certificate:
        assert type(t) is int and t > 0
        if tag == "d":
            A, B = clique(left), clique(right)
            assert len(B) == 8
            add(-t, A, B)
            D += t
            rhs -= t * len(A - B)
        elif tag == "b":
            A = clique(right)
            assert left in H and left not in A
            add(t, {left}, A)
            rhs += t
        else:
            assert tag == "p" and len(rest) == 2
            x, Y = left, clique(right)
            assert x in H and x not in Y
            B, C = map(clique, rest)
            S = Y | {x}
            assert S.isdisjoint(B | C)
            common = H[x] & set.union(*(H[y] for y in Y))
            assert not (B & C & common)
            clique_intersection = (B | C) & common
            assert all(v not in H[u] for u, v in combinations(clique_intersection, 2))
            add(9 * t, {x}, Y)
            add(4 * t, S, B)
            add(4 * t, S, C)
            rhs += t * (1 + 8 * len(S))
    assert all(v >= 0 for v in c.values()) and D > 0 and rhs < 0
    return -rhs, D


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the integer checks.")
    data = json.loads(Path(__file__).with_suffix(".json").read_text())
    assert len(data) == 2
    for graph, cert, expected in zip((graph8, graph16), data, ((22, 21), (10, 11))):
        H, _ = graph()
        p, q = verify(H, cert)
        assert p * expected[1] == q * expected[0]
        print(graph.__name__, len(cert), "inequalities give", str(q) + " delta >=", p)
