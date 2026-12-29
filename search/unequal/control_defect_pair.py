"""Compare the ordered defect tests with individual complex and real vectors."""

from collections import defaultdict
from fractions import Fraction as Q

import joint_defect_pair
import joint_density
import joint_spectral
import review_joint as formal
from control import asymmetric_h33, h33, observe, refined_h33, assignment
from control_joint import assignment_joint_density
from control_spectral import spectral_values
from unequal import build


def complex_check():
    d = formal.Check()
    d.run()
    for (o, side, edge, n), facts in d.pairs.items():
        a, b, _ = o
        samples = len(formal.orders[o]) * a * (b if side else a - 1)
        row = d.s.views[o].pairs[(0, side), ((0, 1),) if edge else (), n]
        expected = 0
        for _, _, _, i, j, _ in facts:
            x = formal.S[i]
            y = formal.f[j] - formal.psi.scale(formal.p[j].numerator, formal.p[j].denominator)
            value = formal.ip(x, x) * formal.ip(y, y) - formal.sq(formal.dot(x, y))
            expected += 100 * value / (formal.p[i] * formal.p[j])
        d.check("partner determinant", joint_defect_pair.slack(d.s, o, row), expected / samples)
    print(len(d.pairs), "complex profile identities")


def real_check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    data = named.data
    s = build(sizes, records)
    values, _ = assignment(named, orders, s)
    G, L = data.G, data.L
    D = G[-1][-1]
    values = {i: x * D**2 for i, x in values.items()}
    joint_density.apply(s)
    joint_spectral.apply(s)
    assignment_joint_density(s, data, values)
    values.update(spectral_values(named, orders, s, values[0]))

    # Write both vectors in the f basis with denominators LD and D.
    E = data.E
    m = G[-1]
    S = [
        [(j, 2 * G[i][j] * (L // m[j]) * D) for j in E[i]] + [(i, -L * D), (-1, -3 * L * m[i])]
        for i in range(len(E))
    ]
    T = [[(i, D), (-1, -m[i])] for i in range(len(E))]

    def dot(u, v):
        return sum(x * y * G[i][j] for i, x in u for j, y in v)

    tested = 0
    for o, v in s.views.items():
        exact = defaultdict(Q)
        for order in orders[o]:
            A, B, C = (data.C[k] for k in order)
            for i in A:
                for side, source in enumerate((A, B)):
                    for j in source:
                        if i == j:
                            continue
                        cells = tuple(
                            tuple(
                                sum(
                                    (int(h in E[i]) + 2 * int(h in E[j])) == mask
                                    for h in context
                                    if h not in (i, j)
                                )
                                for mask in (1, 2, 3)
                            )
                            for context in (A, B, C)
                        )
                        a, b = S[i], T[j]
                        det = dot(a, a) * dot(b, b) - dot(a, b) ** 2
                        assert det >= 0
                        exact[side, j in E[i], cells] += Q(100 * det, m[i] * m[j] * L**2 * D**4)
        for p in v.pairs.values():
            side = p.colours[1]
            den = len(orders[o]) * o[0] * (o[1] if side else o[0] - 1)
            key = side, bool(p.edges), p.counts
            assert key in exact
            row = joint_defect_pair.slack(s, o, p)
            assert den * sum(values[i] * x for i, x in row.items()) == values[0] * exact[key]
            tested += 1
    print(sizes, tested, "real profile determinants")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in h33, asymmetric_h33, refined_h33:
        real_check(*case())
    complex_check()
