"""Direct complex checks of the triple threshold tests on one maximal input."""

from collections import defaultdict

import joint_triples_threshold as threshold
from review_joint import N, P, Q, f, orders, p, psi, sumf
from review_joint_columns import Audit, accum, gram


def direct(d):
    def deficit(z):
        return sum((10 - 90 * p[j] for j in z), Q(0))

    for o in orders:
        mats = dict(threshold.rows(d.s, o))
        totals = {k: defaultdict(Q) for k in mats}
        cuts = {k: [Q(0)] * (len(M) + 1) for k, M in mats.items()}

        def put(k, w, cols, parts, mats=mats, o=o, totals=totals, cuts=cuts):
            assert k in mats and w >= 0
            if not w:
                return
            weight = Q(w, len(orders[o]))
            accum(totals[k], gram(dict(enumerate(cols))), 10 * weight)
            for i, z in enumerate(parts):
                cuts[k][i] += deficit(z) * weight

        for A, B, C in orders[o]:
            for x in A:
                L, J = N[x] & B, N[x] & C
                h = len(L), len(J)
                head = [psi, f[x], sumf(L), sumf(J), P(B, f[x])]
                for y in A - {x}:
                    R = L - N[y]
                    U = (N[y] & C) - J
                    if not U:
                        continue
                    r, u = len(R), len(U)
                    sets = [{x}, {y}, A - {x, y}, L, B - L, J]
                    cols = head + [f[y]]
                    count = 0
                    for v in U:
                        T = L & N[v]
                        assert T and T <= R
                        count += len(T)
                        for k in range(max(2, len(T)), r):
                            put((h, "cut", k), 1, cols + [f[v]], sets + [{v}, C - {v} - J])
                    put((h, "edges", 0), count - max(r, u), cols, sets + [C - J])
        for k, M in mats.items():
            d.compare("threshold " + k[1], range(len(M)), M, totals[k])
            for t, z in zip(threshold.deficits(o, k, M), cuts[k], strict=True):
                d.check("threshold deficits", t, z)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    d = Audit()
    d.run()
    direct(d)
    print({k: v for k, v in d.tests.items() if k.startswith("threshold")})
