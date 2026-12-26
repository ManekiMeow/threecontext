"""Recompute the trace and local moment identities over Gaussian rationals.

H33 checks the local PSD conditions and uses its actual event count.
The complex indefinite fixture checks identities only. No optimizer.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import comb, lcm
from types import SimpleNamespace

from audit_h33 import Data, h33, psd_rank
from audit_minimum import CONTEXTS, E, I, R
from audit_twice import Geometry
from d19 import cap
from model import System
from pencil import apply


def traces(R, I, m, L):
    """Traces of (G-I)^j via a similar matrix with row denominators m_i."""
    n = len(m)
    rows = [
        [
            (j, (L // t) * R[i][j], (L // t) * I[i][j])
            for j in range(n)
            if j != i and (R[i][j] or I[i][j])
        ]
        for i, t in enumerate(m)
    ]
    powers = [[(int(i == j), 0) for j in range(n)] for i in range(n)]
    out = [n]
    for k in range(1, 6):
        result = []
        for row in rows:
            v = []
            for j in range(n):
                x = y = 0
                for l, a, b in row:
                    c, d = powers[l][j]
                    x += a * c - b * d
                    y += b * c + a * d
                v.append((x, y))
            result.append(v)
        powers = result
        assert sum(row[i][1] for i, row in enumerate(powers)) == 0
        out.append(F(sum(row[i][0] for i, row in enumerate(powers)), L**k))
    return out


def check(contexts, E, R, I, physical):
    n = sum(map(len, contexts))
    m = [R[i][i] for i in range(n)]
    scale = sum(m[i] for i in contexts[0])
    geo = Geometry(R, I, E, contexts, scale * lcm(*m) ** 2)
    values = Counter()
    direct = defaultdict(Counter)
    D = Q = C = X = 0

    def times(s, v):
        return [(i, s * x, s * y) for i, x, y in v]

    for A, B, Z in permutations(contexts):
        for i in A:
            d = tuple(len(E[i].intersection(Y)) for Y in (B, Z))
            t = F(10 * m[i], scale)

            def gram(u, v, i=i):
                return F(geo.inner(u, v), m[i] * geo.L**4)

            # Work with sqrt(p_i) times every column to avoid radicals.
            f = geo.vector([i])
            u, v = geo.project(f, B), geo.project(f, Z)
            z, w = geo.project(u, Z), geo.project(v, B)
            last = times(t, geo.vector(A))
            defect = geo.project(u, A) + times(F(-1, 4), f) + times(F(-3, 40), last)
            q, h, x = gram(u, u), gram(z, z), gram(z, w)
            D += gram(defect, defect)
            Q += q
            C += h
            X += x / 2
            y = t * sum(F(10 * m[j], scale) for j in B if j in E[i])
            for label, amount in [("r", 1), ("t", t), ("q", q), ("w", t * q), ("y", y)]:
                values[label, d] += F(amount, 2 * n)
            values["d19", "half_second", d] += t * t / (4 * n)
            values["four", "C", d] += h / (2 * n)
            values["four", "X", d] += x / (2 * n)
            for k, amount in [((3, 3), h), ((4, 4), gram(w, w)), ((7, 8), x)]:
                values["twice", d, k] += t * amount / (2 * n)
            a, b = cap(d, True)
            if physical:
                assert a >= b * t
            U = [u, v, f + times(-1, u + v), z, w, last]
            V = [z, times(t, z), times(t, geo.vector(set(Z) - E[i]))]
            for label, vec, factor in [("cap", U, a - b * t), ("weighted", U, t), ("local", V, b)]:
                for j, left in enumerate(vec):
                    for k, right in enumerate(vec):
                        direct[label, d][j, k] += factor * gram(left, right) / (2 * n)
            direct["local", d][1, 1] += (a - b * t) * t * h / (2 * n)

    T = traces(R, I, m, geo.L)
    assert T == [n, 0, Q, 0, D + 2 * C + Q / 2 - F(n - 27, 8), 10 * X]
    s = System()
    s.rows = lambda dest, d: [SimpleNamespace(r=s.var("r", d), g=[[], [0, s.var("t", d)]])]
    degrees = sorted(k[1] for k in values if k[0] == "q")
    maps = [{d: s.var(k, d) for d in degrees} for k in ("q", "w", "y")]
    for letter, amount in zip("DCQ", (D, C, Q)):
        values["sum", letter] = amount / 32
    values["four", "fifth"] = X / 32
    marks = apply(s, *(32 * s.var("sum", k) for k in "DCQ"), *maps, dim=not physical)
    nums = {idx: values[key] for key, idx in s.ids.items()}
    nums[0] = 1

    def val(row):
        return sum(nums[k] * v for k, v in row.items())

    # For unequal sizes use uniform roots among all n and both orders.
    assert [val(row) for row in s.eq] == [(n - 30) * a / n for a in (C, X)]
    expected = []
    for d in degrees:
        if d <= d[::-1]:
            expected += [("cap", d), ("weighted", d), ("local", d)]
            if d != d[::-1]:
                expected.append(("local", d[::-1]))
    for idx, key in enumerate(expected):
        matrix = [[val(x) for x in row] for row in s.blocks[idx]]
        assert all(
            x == direct[key][j, k] for j, row in enumerate(matrix) for k, x in enumerate(row)
        )
        if physical:
            den = lcm(*(x.denominator for row in matrix for x in row))
            psd_rank([[int(x * den) for x in row] for row in matrix])
    moments = [
        16 * sum(comb(j, k) * F(-1, 2) ** (j - k) * (T[k] + T[k + 1]) for k in range(j + 1))
        - 48 * F(3, 2) ** j
        for j in range(5)
    ]
    assert moments == [val(row) + (n - 30) * c for row, c in zip(marks, (16, -8, 4, -4, 3))]
    if not physical:
        # Test the dimension-19 recurrence algebraically. Subtract a formal
        # N-19 zero modes without asserting any rank or positivity here.
        t = [
            32
            * (
                sum(comb(j, k) * F(-1, 2) ** (j - k) * T[k] for k in range(j + 1))
                - F(3, 2) ** j
                - (n - 19) * F(-3, 2) ** j
            )
            for j in range(6)
        ]
        for block, (a, b) in zip(s.blocks[-3:-1], [(3, 4), (11, -20)]):
            assert all(
                val(x) == a * t[i + j] + b * t[i + j + 1]
                for i, row in enumerate(block)
                for j, x in enumerate(row)
            )
        assert val(s.pos[-1]) == 240 - 160 * D - 5 * t[4] - 4 * t[5]
        O = Q / 2 + F(3, 8) - D - C
        assert val(s.blocks[-1][0][0]) == 2 * 8640 * (22 - 16 * D - F(221, 270) * O)
        assert val(s.blocks[-1][0][1]) == 105 * (t[2] - 4 * t[4])
        assert val(s.blocks[-1][1][1]) == 105 * t[2]
    print(n, "events, local blocks", len(expected), "trace identities verified")
    return T[5]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    sizes, G = h33()
    t = Data(sizes, G)
    assert check(t.C, t.E, G, [[0] * len(G) for _ in G], True) == F(45, 2)
    check(CONTEXTS, E, R, I, False)
