"""Strengthened determinant tests for 46 contacts. See TT_CENTERED46.md."""

import json
import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path

from tt_centered import (
    HALF,
    UNIT,
    Q,
    V,
    check_constants,
    log_low,
    loss,
    margin,
    sector,
    split,
)

BOX = (F(37, 100), F(1, 2), F(0), F(17, 100))
FILE = Path(__file__).with_suffix(".json")
CUT = F(1074, 10000)
BOUND = 276


def cost(k):
    return F(150 if k <= 2 else 32 if k == 3 else 0, 1000)


def row_test(m, a, b, c, d, g, gamma, j):
    def prove(k, l, r, branch, depth=0):
        """One degree k, one interval of neighbor masses, all probabilities."""
        assert depth <= 25
        hinge = 1 - (10 - k) * CUT
        if l < hinge < r:
            return prove(k, l, hinge, branch) + prove(k, hinge, r, branch)
        tilt = branch * j * (10 - k)
        extra = tilt * CUT - cost(k)

        def coeff(z):
            return g * (z - m) ** 2 - a - b * (z - m) + c * k - tilt

        mid = (l + r) / 2
        lam = max(0, HALF / sector(mid) - coeff(mid))
        low = min(coeff(l), coeff(r)) + lam - g * (r - l) ** 2 / 4
        if low > 0:

            def at(z):
                return (
                    HALF * (1 + log_low((coeff(z) + lam) / 5))
                    + a / 10
                    - c * z
                    - d * (k - F(46, 10))
                    - lam * sector(z)
                    + extra
                    + j * max(0, hinge - z)
                )

            curvature = g / low + 8 * lam / (1 + 3 * l) ** 3
            if min(at(l), at(r)) - curvature * (r - l) ** 2 / 8 >= gamma:
                assert lam <= 30  # Sensitivity bound for TT_CENTERED_STABLE.md
                return 1
        return prove(k, l, mid, branch, depth + 1) + prove(k, mid, r, branch, depth + 1)

    return sum(prove(k, F(k - 1, 9), F(k, 9), branch) for k in range(1, 9) for branch in [0, 1])


def check(box, tree):
    l, r, t, _ = box
    if tree is None:
        assert V(l, t) < 0
        return 0, 0, 1
    if len(tree) == 2:
        (n1, k1, w1), (n2, k2, w2) = [check(B, T) for B, T in zip(split(box), tree)]
        return n1 + n2, k1 + k2, min(w1, w2)
    a, b, c, d, g, gamma, j = [F(z, UNIT) for z in tree]
    assert g >= 0 and j >= 0
    m = margin(box, b, g, gamma) + log_low(F(320, BOUND))
    assert m > 0, (box, tree, m)
    return 1, row_test((l + r) / 2, a, b, c, d, g, gamma, j), m


def two_ones():
    """Integer and rational substitutions for the two-ones corollary."""

    def b(j):
        return (8 + 2 * j) * 8 ** (j - 1) if j else 1

    table = [F(b(j) * b(9 - j), 256**2) for j in range(5)]
    assert table == [6656, 7680, 8448, 8960, 9216]
    target = 277**2
    assert max(max(table[:3]) * 9, max(table) * 8) < target
    assert all(64 * b(j - 2) <= F(4, 5) * b(j) for j in range(3, 7))
    assert max(table) * 9 * F(84, 100) < target

    def limit(j):
        k = 9 - j
        return table[j] * (9 - F(j, 8 + 2 * j) - F(k, 8 + 2 * k))

    assert limit(3) == 76032 < target
    assert limit(4) == 78080
    assert limit(4) - table[4] * F(8, 18) < target
    assert all(864 * 9 ** (j - 3) == F(243, 256) * b(j) for j in (4, 5))
    assert limit(4) * F(243, 256) < target
    assert limit(4) - table[4] * F(3, 16) == 76352 < target
    assert 279**2 < limit(4) < 280**2


def proposal(box):
    from math import log

    import numpy as np
    from scipy.optimize import linprog

    l, r, t, u = map(float, box)
    bound = BOUND
    cut = float(CUT)

    def extras(k, z, p):
        return np.where(k <= 2, 0.150, np.where(k == 3, 0.032, 0)), (10 - k) * np.maximum(
            0, p - cut
        ) - np.maximum(0, 1 - z - (10 - k) * cut)

    m0 = (l + r) / 2

    def points(n):
        k = np.arange(1, 9)[:, None, None]
        z = (k - 1 + np.linspace(0.00001, 1, n)[None, :, None]) / 9
        p = sector(z) * np.linspace(0.04, 1, n)[None, None, :]
        return tuple(v.ravel() for v in np.broadcast_arrays(k, z, p))

    pts = points(6)
    for _ in range(20):
        k, z, p = pts
        low, jensen = extras(k, z, p)
        rows = np.array(
            [
                p - 0.1,
                p * (z - m0),
                z - k * p,
                k - 4.6,
                -p * (z - m0) ** 2,
                np.ones(k.size),
                jensen,
                np.zeros(k.size),
            ]
        ).T
        rhs = -0.5 * np.log(10 * p) - low
        for m in (l, r):
            for h in (t, u):
                rows = np.r_[
                    rows, [[0, -2 * (m - m0), 0, 0, V(m, h) + 2 * (m - m0) ** 2, -20, 0, 1]]
                ]
                rhs = np.r_[rhs, log(Q(m, h) * (1 + m + h) ** 8 * 10**10 / (18 * 9**8 * bound))]
        res = linprog(
            -np.eye(8)[7],
            rows,
            rhs,
            bounds=[(-100, 100)] * 4 + [(0, 400), (-10, 10), (0, 100), (-1, 5)],
        )
        if not res.success or res.x[-1] <= 1e-4:
            return None
        a, b, c, d, g, gamma, j, w = res.x
        valid = w - float(loss(box, F(float(g))))
        if valid < 0.0001:
            return None
        k = np.arange(1, 9)[:, None]
        z = (k - 1 + np.linspace(0.0000001, 1, 3000)[None, :]) / 9
        z = np.sort(np.c_[z, np.clip(1 - (10 - k) * cut, (k - 1 + 0.0000001) / 9, k / 9)], axis=1)
        additions = []
        for branch in (0, 1):
            coeff = g * (z - m0) ** 2 - a - b * (z - m0) + c * k
            p = np.minimum(sector(z), 0.5 / np.maximum(coeff - branch * j * (10 - k), 1e-10))
            low, jensen = extras(k, z, p)
            residual = (
                -0.5 * np.log(10 * p)
                + p * coeff
                + 0.1 * a
                - c * z
                - d * (k - 4.6)
                - gamma
                - low
                - j * jensen
            )
            if residual.min() <= -valid / 50:
                idx = np.where(
                    (residual <= np.roll(residual, 1, 1))
                    & (residual <= np.roll(residual, -1, 1))
                    & (residual < 1e-5)
                )
                additions.append((k[idx[0], 0], z[idx], p[idx]))
        if not additions:
            values = [a, b, c, d, g, gamma - valid / 32, j]
            return [round(UNIT * float(x)) for x in values]
        for new in additions:
            pts = [np.r_[x, y] for x, y in zip(pts, new)]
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
    two_ones()
    l, r, t, u = BOX
    assert F(30, 81) > l > F(7, 20)
    assert V(l, u) < 0 and V(r, t) == 0 and 1 + l - 8 * u > 0
    assert Q(l, u) > 0 and 16 * (l + u) > 7

    def lower(x):
        return BOUND * sum(x**i / factorial(i) for i in range(6))

    assert lower(cost(2)) > 320 and lower(5 * cost(3)) > 320
    print("determinant floors", [1 + lower(n * cost(3)) // 1 for n in range(5)])
    if "--generate" in sys.argv:
        FILE.write_text(json.dumps(generate(BOX)) + "\n")
    n, k, w = check(BOX, json.loads(FILE.read_text()))
    print(f"{n} coefficient sets, {k} degree intervals, log margin > {10**6 * w // 1}/1000000")
