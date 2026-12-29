"""Check the two-neighbor simplex specialization and the weighted scalar and Gram formulas.
Run from search/unequal as python3 -B -S check_low_positive.py.
"""

from collections import Counter
from fractions import Fraction as Q
from math import lcm
from types import SimpleNamespace

import joint_five_marks
from check_low_profiles import marks, profiles, upper
from unequal import Form


def simplex():
    x, y, lam = Q(8, 39), Q(12, 65), Q(130, 47)
    assert 0 < y <= x < 1
    # Sides are opposite and same, in that order. At h=2 the simplex
    # average vanishes. At h=1 its norm is one.
    a2 = (x, 1 / x)
    sa = (y, y / x)
    g = [2 * (1 + sa[j]) / (1 + a2[j]) for j in range(2)]
    assert 2 * lam * (sum(g) - 1) == (1 + y * y / x) * lam**2
    for j in (0, 1):
        b1 = g[j] / (1 + sa[j])
        assert 2 * b1 - b1 * b1 * (1 + a2[j]) == 0
    q = 55225 * ((1 + lam) ** 2 - 2 * lam * g[1])
    assert q == 585625 and [55225 * (2 * z - z * z) for z in g] == [3696, 48336]
    assert Q(55225, 585625) == Q(2209, 23425) < Q(5, 53)
    # Degree-three specialization retained at these mixed labels.
    lam = Q(5, 4)
    assert 16 * (2 * lam * (2 + Q(6, 5) - 1) - 2 * lam**2) == 38
    for degree in (1, 2, 3):
        q = Q(3 - degree, 2 * degree)
        v = Q(6, 5) / (1 + 2 * q)
        assert 16 * (2 * v - v * v * (1 + 4 * q)) == Q(64, 25) * degree * (degree - 1)
    assert 16 * ((1 + lam) ** 2 - lam * Q(12, 5)) == 33
    print("Degree-two and degree-three simplex costs and degree-two cap checked.")


def norm(row):
    return tuple(sorted((k, v) for k, v in row.items() if v))


def check():
    labels = {
        (o, d) for p in profiles() for o, d in marks(p) if (o, d) <= ((o[0], o[2], o[1]), d[::-1])
    }
    cnt = Counter()
    for o, d in sorted(labels):
        a, b, c = o
        for slack in (0, 1):
            # In D-1 both opposite contexts can supply a two.
            # In 4-H the partner can only be in the eleven.
            visible = [slack == 1 and k == 10 for k in o[1:]]
            vals = [Form({i: 1}) for i in range(7)]
            for j in (0, 1):
                if not visible[j]:
                    vals[5 + j] = None
            s = SimpleNamespace(context_sizes=(10, 10, 11), pos=[], blocks=[])
            joint_five_marks._positive(s, o, d, vals)
            q, t, u, m, n, _z, _w = vals
            top = upper(o, d)
            p, h = top.as_integer_ratio()
            expect = [p * q - h * t, p * t - h * u]
            if a == 10:
                expect.extend(
                    [9000 * t - 2431 * q, (9000 * p + 2431 * h) * t - 2431 * p * q - 9000 * h * u]
                )
            blocks = [[[q, t], [t, u]]]
            # Three mutually orthogonal list/remaining sectors.
            mass = [m, n, 10 * q - m - n]
            caps = [d[0], d[1], min(9, b + c - 9 - sum(d))]
            hidden = [j for j in range(2) if not visible[j]] + [2]
            left = t
            for j, (k, size) in enumerate(zip(d, (b, c))):
                expect.extend(
                    [10 * k * q - 9 * mass[j], 9 * mass[j] - 10 * max(0, k + 9 - size) * q]
                )
                if size == 10:
                    gap = o[2 - j] - d[1 - j]
                    assert 5 * (gap - 1) > 10 + Q(10 * k, 3)
                    expect.append(5 * (gap - 1) * q - 9 * t - 3 * mass[j])
                if visible[j]:
                    energy = vals[5 + j]
                    left = left - energy
                    blocks.append([[mass[j], t], [t, energy]])
                    expect.append(10 * k * energy - 9 * u)
            rem = [[mass[j] if j == k else Form() for k in hidden] + [t] for j in hidden]
            rem.append([t] * len(hidden) + [left])
            blocks.append(rem)
            assert all(x > 0 for x in caps)
            cauchy = sum(Q(1, caps[j]) for j in hidden)
            den = lcm(*(caps[j] for j in hidden))
            expect.append(10 * den * left - int(9 * den * cauchy) * u)
            assert Counter(map(norm, s.pos)) == Counter(map(norm, expect))
            assert len(s.blocks) == len(blocks)
            for x, y in zip(s.blocks, blocks):
                assert [list(map(norm, r)) for r in x] == [list(map(norm, r)) for r in y]
                cnt["entries"] += len(x) ** 2
            cnt["blocks"] += len(blocks)
            cnt["slacks"] += len(expect)
    print("Weighted marks", dict(cnt))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    simplex()
    check()
