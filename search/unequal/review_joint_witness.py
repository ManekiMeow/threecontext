"""Direct complex control of the two witness multiplicities on one maximal input."""

from collections import defaultdict

import joint_triples_witness as witness
from review_joint import N, P, Q, f, orders, p, psi, sumf
from review_joint_columns import Audit, accum, gram


def direct(d):
    def deficit(z):
        return sum((10 - 90 * p[j] for j in z), Q(0))

    for o in orders:
        mats = dict(witness.rows(d.s, o))
        totals = {k: defaultdict(Q) for k in mats}
        cuts = {k: [Q(0)] * 8 for k in mats}
        for A, B, C in orders[o]:
            for x in A:
                L, J = N[x] & B, N[x] & C
                h = len(L), len(J)
                head = [psi, f[x], sumf(L), sumf(J), P(B, f[x])]
                for i in L:
                    for v in C - J - N[i]:
                        count = len(A & N[v] & N[i])
                        cols = head + [f[i], f[v], P([i], f[x])]
                        sets = [{x}, A - {x}, {i}, L - {i}, B - L, J, {v}, C - {v} - J]
                        for tag, w in (("lower", count - 1), ("upper", len(A & N[v]) - count)):
                            assert w >= 0
                            k = h, tag
                            fac = Q(w, len(orders[o]))
                            accum(totals[k], gram(dict(enumerate(cols))), 10 * fac)
                            for r, z in enumerate(sets):
                                cuts[k][r] += deficit(z) * fac
        for k, M in mats.items():
            d.compare("witness " + k[1], range(8), M, totals[k])
            for t, z in zip(witness.deficits(o, k, M), cuts[k], strict=True):
                d.check("witness deficits", t, z)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    d = Audit()
    d.run()
    direct(d)
    print({k: v for k, v in d.tests.items() if k.startswith("witness")})
