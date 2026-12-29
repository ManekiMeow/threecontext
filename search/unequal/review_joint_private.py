"""Direct enumeration of surviving triples in one fixed maximal formal example.

No inference of positivity. Run python3 -B -S review_joint_private.py.
"""

from collections import defaultdict

from review_joint import N, P, Q, f, orders, p, psi, sumf
from review_joint_columns import Audit, accum, gram


def private(d):
    import joint_triples_private

    def deficit(z):
        return sum((10 - 90 * p[j] for j in z), Q(0))

    for o in orders:
        mats = dict(joint_triples_private.rows(d.s, o))
        totals = {k: defaultdict(Q) for k in mats}
        cuts = {k: [Q(0)] * 9 for k in mats}
        for A, B, C in orders[o]:
            for x in A:
                L, J = N[x] & B, N[x] & C
                h = len(L), len(J)
                head = [psi, f[x], sumf(L), sumf(J), P(B, f[x])]
                for y in A - {x}:
                    R = L - N[y]
                    U = (N[y] & C) - J
                    for v in U:
                        T = L & N[v]
                        assert T and T <= R
                        if len(R) == 1 or len(U) == 1:
                            assert T == R and (h, len(T)) in mats
                            continue
                        k = h, len(T)
                        if k not in mats:
                            continue
                        cols = head + [f[y], f[v], sumf(T), P(T, f[x])]
                        accum(totals[k], gram(dict(enumerate(cols))), Q(10, len(orders[o])))
                        sets = [{x}, {y}, A - {x, y}, T, L - T, B - L, {v}, J, C - {v} - J]
                        for r, z in enumerate(sets):
                            cuts[k][r] += deficit(z) / len(orders[o])
        for k, M in mats.items():
            d.compare("private", range(9), M, totals[k])
            for t, z in zip(joint_triples_private.deficits(o, k, M), cuts[k], strict=True):
                d.check("private deficits", t, z)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    d = Audit()
    d.run()
    private(d)
    print({k: v for k, v in d.tests.items() if k.startswith("private")})
