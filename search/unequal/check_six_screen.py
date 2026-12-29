"""Independently compare the linear forms passed to joint_screen.apply with
the necessary local tests, row by row. One ordered profile at a time.
Pair t² and product are treated as abstract marks to isolate this generator.
From search/unequal run PYTHONPATH=$PWD python3 -B -S <script>.
"""

from collections import Counter
from fractions import Fraction as Q
from types import SimpleNamespace
from unittest.mock import patch

import joint_covariance
import joint_screen
import joint_six
import joint_spectral
from check_six_preconditions import cells, direct, lists, ndegs, upper
from unequal import Form, total

from projections import Pair, Projected  # isort: skip

F, T, S, H, U = [Form({k: 1}) for k in range(5)]  # frequency,t,partner t,t²,t*t'
ONE = Form({100: 1})


def m(x, b):
    return Form({4 + 4 * x + b: 1})


def expected(p):
    o, t, edge, n = p
    (left, d), (right, e) = ndegs(p)
    a, b, _c = o
    if a == 11:
        yield 4 * ONE
        yield 2 * ONE
    elif b == 11:
        yield ONE
    elif b == 10:
        yield 4 * ONE - 10 * int(d[0] == 6 and not t) * F
        if d[0] == 6 and not t:
            yield 91 * F - 100 * T
            if e[0] == 6:
                yield 177 * F - 100 * (T + S)
    l, r = upper(left, d).as_integer_ratio()
    k, f = upper(right, e).as_integer_ratio()
    yield l * F - r * T
    yield l * T - r * H
    yield l * S - r * U
    yield l * k * F - r * k * T - l * f * S + r * f * U
    if a == 10:
        yield 9000 * T - 2431 * F
        yield 9000 * U - 2431 * S
        yield (9000 * l + 2431 * r) * T - 2431 * l * F - 9000 * r * H
        yield 9000 * k * T - 2431 * k * F - 9000 * f * U + 2431 * f * S
    elif not t:
        yield 9000 * (T + S) - 2431 * F
        yield 9000 * (H + U) - 2431 * T
    for y in (1, 2):
        if o[y] == 10:
            misses = o[3 - y] - d[(3 - y) - 1]
            L = total(m(y, bit) for bit in (1, 3) if n[y][bit - 1])
            if edge and t == y:
                L.add(S)
            yield (5 * misses - 5) * F - 9 * T - 3 * L
    caps = {}
    for x, bits, count, y, r, seats, miss in cells(p):
        key = x, bits, count
        caps[key] = min(caps.get(key, Q(10 * count, 9)), lists(seats, r, miss, count))
    for (x, bits, count), q in caps.items():
        if bits:
            L = m(x, bits)
        else:
            L = 10 * F - total(m(x, j) for j in (1, 2, 3) if n[x][j - 1])
            if x == 0:
                L.add(T, -1)
            if x == t:
                L.add(S, -1)
        if o[x] == 10:
            yield 9000 * L - (2431 * count) * F
        elif count >= 2:
            yield 18000 * L - (2431 * count) * F
        if q < Q(10 * count, 9):
            yield q.numerator * F - q.denominator * L


def actual(p):
    o, t, edge, n = p
    v = Projected()
    v.context_sizes = o
    a = [(x, r) for x in range(3) for r in (1, 2, 3) if n[x][r - 1]]
    g = [[None] * (3 + len(a)) for _ in range(3 + len(a))]
    g[1][1] = g[0][1] = T
    g[2][2] = g[0][2] = S
    for i, (x, k) in enumerate(a, 3):
        g[i][i] = g[0][i] = m(x, k)
    v.pairs[p] = Pair(n, (0, t), ((0, 1),) if edge else (), F, g, a, {})
    # Keep the constant independent of the profile frequency.
    system = SimpleNamespace(
        views={o: v}, ids={}, pos=[], one=ONE, context_sizes=(10, 10, 11), dedup=lambda: None
    )
    joint_screen.apply(system, 3, 6)
    return system.pos


def normalize(rows):
    return Counter(tuple(sorted((j, h) for j, h in row.items() if h)) for row in rows)


def check():
    raw = direct.profiles(6)
    dom = {p for p in raw if not all(o[0] == 11 and 6 in d for o, d in ndegs(p))}
    assert dom == joint_six.profiles()
    count = 0
    with (
        patch.object(joint_covariance, "moment", lambda *args: H),
        patch.object(joint_spectral, "pair", lambda *args: U),
    ):
        for p in sorted(dom):
            got = normalize(actual(p))
            want = normalize(expected(p))
            assert got == want, (p, got - want, want - got)
            count += got.total()
    print(
        len(dom),
        "isolated ordered profiles,",
        count,
        "row comparisons, including repeated count rows",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
