"""Centered contact matrix determinant bound. Run with the standard library.
Optional --generate uses NumPy and SciPy to propose rational coefficients.
"""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

FILE = Path(__file__).with_suffix(".json")
UNIT = 10**7
BOX = (F(38, 100), F(1, 2), F(0), F(17, 100))
S = 10**14
HALF = F(1, 2)


def log_low(x):
    """Lower bound by scaling to [1,2] and truncating the atanh series."""
    n, d = x.numerator, x.denominator
    assert n > 0
    k = n.bit_length() - d.bit_length()
    if k >= 0:
        d <<= k
    else:
        n <<= -k
    if n < d:
        k -= 1
        n *= 2
    assert d <= n <= 2 * d
    t = S * (n - d) // (n + d)
    power = t
    value = k * (69314718055994 if k >= 0 else 69314718055995)
    for j in range(13):
        value += 2 * power // (2 * j + 1)
        power = power * t * t // (S * S)
    return F(value, S)


def check_constants():
    # log 2, its positive partial sum and a geometric tail bound
    a = sum(2 * F(1, 3) ** j / j for j in range(1, 32, 2))
    assert (
        69314718055994 < a * S < (a + 2 * F(1, 3) ** 33 / (33 * (1 - F(1, 9)))) * S < 69314718055995
    )
    l, r, t, u = BOX
    assert F(31, 81) > l > F(7, 20)
    assert V(l, u) < 0 and V(r, t) == 0
    assert 1 + l - 8 * u > 0
    assert qmin(BOX) > 0


def Q(m, h):
    return 3 - 7 * m + 8 * (m + h) ** 2 - 16 * h


def V(m, h):
    return (-10 * m * m + 7 * m - 1 - 8 * h * h) / 9


def qmin(box):
    l, r, _, u = box
    return Q(max(l, min(r, F(7, 16) - u)), u)


def loss(box, g):
    l, r, t, u = box
    mx = max(Q(l, t), Q(r, t))
    m_curv = 16 / qmin(box) - 16 * g / 9
    h_curv = 16 * g / 9 - 16 * (mx + 2 * (5 - 9 * r)) / mx**2 - 8 / (1 + r + u) ** 2
    return (max(0, m_curv) * (r - l) ** 2 + max(0, h_curv) * (u - t) ** 2) / 8


def margin(box, b, g, gamma):
    l, r, t, u = box
    m0 = (l + r) / 2

    def objective(m, h):
        w = Q(m, h) * (1 + m + h) ** 8 * 10**10 / (18 * 9**8 * 320)
        return log_low(w) + 2 * b * (m - m0) - g * (V(m, h) + 2 * (m - m0) ** 2) + 20 * gamma

    return min(objective(m, h) for m in (l, r) for h in (t, u)) - loss(box, g)


def split(box):
    l, r, t, u = box
    if r - l >= u - t:
        return (l, (l + r) / 2, t, u), ((l + r) / 2, r, t, u)
    return (l, r, t, (t + u) / 2), (l, r, (t + u) / 2, u)


def sector(z):
    return z * (1 - z) / (1 + 3 * z)


def row_test(m, a, b, c, d, g, gamma):
    def prove(k, l, r, depth=0):
        """One degree k, one interval of neighbor masses, all probabilities."""
        assert depth <= 25

        def coeff(z):
            return g * (z - m) ** 2 - a - b * (z - m) + c * k

        mid = (l + r) / 2
        lam = max(0, HALF / sector(mid) - coeff(mid))
        low = min(coeff(l), coeff(r)) + lam - g * (r - l) ** 2 / 4
        if low > 0:

            def at(z):
                return (
                    HALF * (1 + log_low((coeff(z) + lam) / 5))
                    + a / 10
                    - c * z
                    - d * (k - F(47, 10))
                    - lam * sector(z)
                )

            curvature = g / low + 8 * lam / (1 + 3 * l) ** 3
            if min(at(l), at(r)) - curvature * (r - l) ** 2 / 8 >= gamma:
                assert lam <= 9  # Sensitivity bound for TT_CENTERED_STABLE.md
                return 1
        return prove(k, l, mid, depth + 1) + prove(k, mid, r, depth + 1)

    return sum(prove(k, F(k - 1, 9), F(k, 9)) for k in range(1, 9))


def check(box, tree):
    l, r, t, _ = box
    if tree is None:
        assert V(l, t) < 0
        return 0, 0, 1
    if len(tree) == 2:
        (n1, k1, w1), (n2, k2, w2) = [check(B, T) for B, T in zip(split(box), tree)]
        return n1 + n2, k1 + k2, min(w1, w2)
    a, b, c, d, g, gamma = [F(z, UNIT) for z in tree]
    assert g >= 0 and d >= 0
    m = margin(box, b, g, gamma)
    assert m > 0, (box, tree, m)
    return 1, row_test((l + r) / 2, a, b, c, d, g, gamma), m


def proposal(box):
    from math import log

    import numpy as np
    from scipy.optimize import linprog

    l, r, t, u = map(float, box)
    m0 = (l + r) / 2

    def points(n):
        k = np.arange(1, 9)[:, None, None]
        z = (k - 1 + np.linspace(0.00001, 1, n)[None, :, None]) / 9
        p = sector(z) * np.linspace(0.04, 1, n)[None, None, :]
        return tuple(v.ravel() for v in np.broadcast_arrays(k, z, p))

    pts = points(6)
    for _ in range(15):
        k, z, p = pts
        rows = np.array(
            [
                p - 0.1,
                p * (z - m0),
                z - k * p,
                k - 4.7,
                -p * (z - m0) ** 2,
                np.ones(k.size),
                np.zeros(k.size),
            ]
        ).T
        rhs = -0.5 * np.log(10 * p)
        for m in (l, r):
            for h in (t, u):
                rows = np.r_[rows, [[0, -2 * (m - m0), 0, 0, V(m, h) + 2 * (m - m0) ** 2, -20, 1]]]
                rhs = np.r_[rhs, log(Q(m, h) * (1 + m + h) ** 8 * 10**10 / (18 * 9**8 * 320))]
        res = linprog(
            -np.eye(7)[6],
            rows,
            rhs,
            bounds=[(-100, 100)] * 3 + [(0, 100), (0, 400), (-10, 10), (-1, 5)],
        )
        if not res.success or res.x[-1] <= 1e-4:
            return None
        a, b, c, d, g, gamma, w = res.x
        valid = w - float(loss(box, F(float(g))))
        if valid < 0.0001:
            return None
        k = np.arange(1, 9)[:, None]
        z = (k - 1 + np.linspace(0.0000001, 1, 2000)[None, :]) / 9
        coeff = g * (z - m0) ** 2 - a - b * (z - m0) + c * k
        p = np.minimum(sector(z), 0.5 / np.maximum(coeff, 1e-10))
        residual = -0.5 * np.log(10 * p) + p * coeff + 0.1 * a - c * z - d * (k - 4.7) - gamma
        if residual.min() > -valid / 50:
            values = [a, b, c, d, g, gamma - valid / 32]
            return [round(UNIT * float(x)) for x in values]
        idx = np.where(
            (residual <= np.roll(residual, 1, 1))
            & (residual <= np.roll(residual, -1, 1))
            & (residual < 1e-5)
        )
        pts = [np.r_[x, y] for x, y in zip(pts, (k[idx[0], 0], z[idx], p[idx]))]
    return None


def generate(box, depth=0):
    assert depth < 22, box
    if V(box[0], box[2]) < 0:
        return None
    proposal_rows = proposal(box)
    if proposal_rows is None:
        return [generate(b, depth + 1) for b in split(box)]
    check(box, proposal_rows)
    return proposal_rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    check_constants()
    if "--generate" in sys.argv:
        FILE.write_text(json.dumps(generate(BOX)) + "\n")
    n, k, w = check(BOX, json.loads(FILE.read_text()))
    print(f"{n} coefficient sets, {k} degree intervals, log margin > {10**6 * w // 1}/1000000")
