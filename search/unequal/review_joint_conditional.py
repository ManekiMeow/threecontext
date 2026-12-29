"""Direct complex identities for joint_five_check.finish with --conditional.

Use the 443 observed records on the formal maximal graph. No PSD claim.
"""

from fractions import Fraction as Q

import joint_covariance
import joint_defect_pair
import joint_five_check
import joint_five_marks
import review_joint as v


def check():
    if not __debug__:
        raise RuntimeError("Assertions required")
    d = v.Check()
    d.run()
    s = d.s
    for (o, side, edge, n), facts in d.pairs.items():
        row = s.views[o].pairs[(0, side), ((0, 1),) if edge else (), n]
        d.put(
            joint_covariance.moment(s, o, row),
            Q(100, len(v.orders[o]) * o[0] * (o[1] if side else o[0] - 1))
            * sum(v.p[i] ** 2 for _, _, _, i, _, _ in facts),
        )
    for o, deg in d.roots:
        for g, ws in joint_five_marks._weights(s, o, deg, "XYZ", {}).items():
            for j, w in enumerate(ws):
                if w is None:
                    continue
                base = joint_five_marks._moments(s, o, deg)
                d.check("marks", w, {"X": 1, "Y": 7, "Z": 1}[g] * d.val(base[j]))
    args = joint_five_check.parse().parse_args(
        ["XYZ", "--X", "2", "--Y", "8", "--Z", "2", "--edges", "34", "--conditional"]
    )
    n = len(d.s.ids)
    joint_five_check.finish(s, args)
    assert len(d.s.ids) == n
    for (o, side, edge, counts), facts in d.pairs.items():
        row = s.views[o].pairs[(0, side), ((0, 1),) if edge else (), counts]
        weight = Q(100, len(v.orders[o]) * o[0] * (o[1] if side else o[0] - 1))
        target = Q(0)
        for A, B, C, i, j, _ in facts:
            y = v.f[i]
            for k in v.N[i]:
                y -= v.P([k], v.f[i]).scale(2)
            a, b = v.dot(v.f[j], y)
            pi, pj = v.p[i], v.p[j]
            # y=-(2F-3I)f_i. Compute the uncentered 3x3 determinant of (psi,y,f_j).
            # In the formal indefinite metric norm(y)^2 still equals p_i.
            assert v.ip(y, y) == pi and v.ip(v.psi, y) == -3 * pi
            det = pi * pj - 9 * pi * pi * pj - pj * pj * pi - a * a - b * b - 6 * pi * pj * a
            target += weight * det / (pi * pj)
        d.check("pair 3x3", joint_defect_pair.slack(s, o, row), target)
    d.equations("marked")
    print(d.tests)


if __name__ == "__main__":
    check()
