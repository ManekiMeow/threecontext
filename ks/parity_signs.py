"""Optional verification of the sign tables in Steps 5 and 8 of parity_bounds.md."""

from itertools import combinations, permutations
import sympy as sp

edges = tuple("".join(i) for i in combinations("12345", 2))
signs = {e: sp.Matrix([1 if v in ("0" + e) else -1 for v in "012345"]) for e in edges}


def gram(ee):
    M = sp.Matrix.hstack(*(signs[e] for e in ee))
    return M.T * M


def poly(ee):
    return str(sp.factor(gram(ee).charpoly("t").as_expr()))


def conj(E, perm):
    D = []
    for e in E:
        a = {perm[int(k)] for k in "0" + e}
        if "0" not in a:
            a = set("012345") - a
        D.append("".join(sorted(a - {"0"})))
    return tuple(sorted(D))


t1 = [
    "12 13 14 23 24",
    "12 23 34 14 15",
    "12 13 23 14 15",
    "12 13 23 14 45",
    "12 13 23 14 25",
    "12 23 34 45 15",
]
t2 = ["15 25 35 45", "12 13 23 45", "12 14 23 34", "23 24 34 45", "15 24 34 45", "12 15 23 34"]
for n, table in ((5, t1), (4, t2)):
    allsets = set(combinations(edges, n))
    used = set()
    for es in table:
        E = es.split()
        maps = {conj(E, "0" + "".join(p)) for p in permutations("12345")}
        assert not used.intersection(maps)
        used |= maps
        print(es, len(maps), poly(E))
    assert used == allsets
for es, p in zip(t2[-3:], ["013452", "203415", "304125"]):
    print(es, conj(es.split(), p))
    assert conj(es.split(), p) == ("25", "34", "35", "45")
act = [e for e in edges if e not in ("25", "34", "35", "45")]
half = sp.Rational(1, 2)
for x in [[3, -3, -2, 0, 0, 2], [-2, 2, -3, 0, 0, 3], [2, 2, -half, -3 * half, -3 * half, -half]]:
    print(x, sum(i * i for i in x), [signs[e].dot(sp.Matrix(x)) for e in act])
