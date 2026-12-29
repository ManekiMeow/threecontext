"""Integer proof excluding a singleton of reverse degree five between tens at 31."""

import gzip
import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path

from tt_high_minor import cases, dot, gram, inv
from tt_leaf import Leaf, check
from unequal import Bank

DATA = Path(__file__).with_name("tt_leaf_reverse.json.gz")
I = range(9)
D = 10**6
X = Q(27, 100)
T = Q(1675, 1000)
KINK = T - 4 * X
LIMIT = Q(704, 1000)
ETA = Q(54, 100) * X
KS = Q(1, 5)
KR = -Q(1, 40)
HS = KS - Q(1, 3)
HR = KR + Q(1, 3)
U = (
    4 * HS**2
    + 5 * HR**2
    + max((h - k * ETA) ** 2 - h**2 for h, k in [(HS, KS), (HR, KR)])
)


def leaf():
    """Use the conclusion of tt_leaf in place of its contrary assumption."""
    s = Leaf(8)
    f, x, b = s.G[0][0], s.G[1][1], s.G[2][2]
    denial = 900 * x - 27 * f
    only = Bank((10, 10, 11))
    only.pos.append(denial)
    only.dedup()
    s.pos.remove(only.pos[0])
    s.pos.extend([-1 * denial, 90000 * x - 2431 * f])
    Bank.dedup(s)
    s.pos.append(1000 * (b + 4 * x) - 1675 * s.sc * s.one)
    return s


def lower(t):
    x = min(X, (T - t) / 4)
    return 9 - Q(34, 100) * x - t / 4


def positive(fn):
    """Minimum of a quadratic between breakpoints by exact interpolation."""
    for x, z in [(Q(0), KINK), (KINK, LIMIT)]:
        c = fn(x)
        assert c > 0 and fn(z) > 0
        a = 2 * (fn(z) + c - 2 * fn((x + z) / 2))
        b = fn(z) - c - a
        if a > 0 and 0 < -b < 2 * a:
            assert 4 * a * c > b * b


def large():
    """The analytic bound at K >= 8."""
    assert T - 4 * Q(2431, 10000) < LIMIT < Q(8, 9)
    assert 1 - X > (1 - ETA) ** 2
    a, b, w = Q(933, 1000), Q(146, 100), Q(79, 100)
    assert 0 < w < a < b
    assert w < a - a**3 / (a + b) ** 2
    assert (9 - LIMIT - b * b) / 8 > w * w
    assert b * b > 1

    def goal(t):
        return lower(t) - t * U / (2 * w)

    positive(lambda t: goal(t) - b)
    positive(lambda t: (goal(t) - b) ** 2 - 8 * (9 - t - b * b))

    def gap(t):
        count = 8 * (1 - t) + Q(9, 2) * t * t
        m2 = ((9 - t) ** 2 + 80 * (9 - 2 * t) + 16 * count) / 81
        var = m2 - 2 * a * a * (9 - t) + 9 * a**4
        return goal(t) - (
            9 * a + (9 - t - 9 * a * a) / (2 * a) - var / (2 * a * (a + b) ** 2)
        )

    positive(gap)


def independent(g):
    """Return indices of independent rows for a PSD Gram, None if indefinite."""
    a = [list(map(Q, row)) for row in g]
    ids = []
    for i in I:
        t = a[i][i]
        rest = range(i + 1, 9)
        if t < 0 or (t == 0 and any(a[i][j] for j in rest)):
            return None
        if t > 0:
            ids.append(i)
            for j, k in product(rest, repeat=2):
                a[j][k] -= a[j][i] * a[i][k] / t
    return ids


def candidates(g):
    """Possible columns up to sign. Conditions are necessary only."""
    p = independent(g)
    if not p:
        return []
    d, adj = inv([[g[i][j] for j in p] for i in p])
    if len(p) == 9 and isqrt(d) ** 2 != d:
        return []
    out = []
    for rest in product((1, -1), repeat=8):
        v = (1, *rest)
        u = [v[i] for i in p]
        z = [dot(r, u) for r in adj]
        if len(p) == 9:
            if dot(z, u) != d:
                continue
        elif any(
            sum(g[i][j] * x for j, x in zip(p, z, strict=True)) != d * v[i] for i in I
        ):
            continue
        out.append(v)
    return out if len(out) >= len(p) else []


def quadratic(L, h):
    return sum(a * dot(row, h) for a, row in zip(h, L, strict=True))


def shifted(L):
    """Maximum of the shifted quadratic at vertices, up to simultaneous sign."""
    scale = 600000
    base = [scale * HS, scale * HR]
    move = [-scale * KS * ETA, -scale * KR * ETA]
    assert all(x.denominator == 1 for x in base + move)
    best = 0
    for marks in combinations(I, 4):
        h = [int(base[i not in marks]) for i in I]
        r = [int(move[i not in marks]) for i in I]
        for tail in product((1, -1), repeat=8):
            signs = (1, *tail)
            v = [h[i] * signs[i] for i in I]
            u = [dot(row, v) for row in L]
            cost = dot(u, v)
            best = max(best, cost)
            for i in I:
                z = signs[i] * r[i]
                best = max(best, cost + z * (2 * u[i] + z * L[i][i]))
    return Q(best, D * scale**2)


def small(g, cols, cert):
    L = cert["L"]
    assert len(L) == 9 and all(len(row) == 9 for row in L)
    assert all(type(x) is int for row in L for x in row)
    d, adj = inv(L)
    cost = Q(D * sum(adj[i][i] for i in I), d)
    cost += Q(sum(dot(L[i], g[i]) for i in I), 9 * D)
    loss = Q(min(quadratic(L, v) for v in cols), 9 * D)
    om = cert["om"]
    assert type(om) is int and om >= 0
    if om:
        inv([[10000 * D * int(i == j) - om * L[i][j] for j in I] for i in I])
        upper = 10000 * U / om
    else:
        upper = shifted(L)
    for t in (Q(0), KINK, LIMIT):
        assert cost + t * (upper - loss) < 2 * lower(t)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with gzip.open(DATA, "rt") as raw:
        data = json.load(raw)
    check(leaf(), data["leaf"])
    large()
    print("All large-variance inequalities passed")
    table = {tuple(map(tuple, c["key"])): c for c in data["grams"]}
    for k in range(8):
        count = special = 0
        for changes in cases(k):
            g = gram(changes)
            cols = candidates(g)
            if cols:
                cert = table.pop(changes)
                small(g, cols, cert)
                count += 1
                special += cert["om"] == 0
        print(f"K={k} | {len(cases(k))} Grams | {count} duals | {special} sign checks")
    assert not table


if __name__ == "__main__":
    main()
