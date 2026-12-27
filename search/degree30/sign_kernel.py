"""Frame spectrum in sign classes, with the three projections as a joint measure."""

from collections import defaultdict
from functools import lru_cache
from math import comb
from fractions import Fraction as F
import extremes
from model import Form, total


@lru_cache(None)
def power(j):
    """Polynomial S^j in projections on the state complement, S=2F-3I."""
    if j == 0:
        return (("", 1),)
    out = defaultdict(int)
    for w, c in power(j - 1):
        out[w] -= 3 * c
        for b in "abc":
            out[w if w.startswith(b) else b + w] += 2 * c
    return tuple((w, c) for w, c in out.items() if c)


def apply(s, entry, *, dim=False, window=None, q_window=None):
    from curvature import tables

    return build(s, entry, tables(s)[3], dim=dim, window=window, q_window=q_window)


def build(s, entry, t, *, dim=False, window=None, q_window=None):
    # x is |s| on each sign of the largest 18 eigenvalues, 3+s on
    # the nine marked positions. The latter are omitted in dim 19.
    parts = range(2 if dim else 3)
    tops = (11, 15, 20)  # 10 * upper bound on x. Marked support by note 135.

    cap = F(11, 10)
    if q_window is not None:
        if not dim or window is not None:
            raise ValueError("Use a Q window only in dimension 19 and without a negative window")
        window, cap = extremes.overlap(s, q_window)
    if window is not None:
        c, b = extremes.bounds(window)
        limits = min(c, cap), b
        tops = tuple(10 * x for x in limits) + (20,)

    def var(*key):
        return s.var("four", "frame", *key)

    def test(seq, top):
        n = len(seq) - 1
        bound = F(top, 10)
        hi, unit = (top, 10) if type(top) is int else (bound.numerator, bound.denominator)
        if n % 2:
            L = [seq[1:], [hi * x - unit * y for x, y in zip(seq, seq[1:])]]
        else:
            L = [seq, [hi * x - unit * y for x, y in zip(seq[1:], seq[2:])]]
        for m in L:
            ids = range((len(m) + 1) // 2)
            s.blocks.append([[m[i + j] for i in ids] for j in ids])

    def coeff(a, j):
        if a == 2:
            return [(k, comb(j, k) * (-3) ** (j - k)) for k in range(j + 1)]
        return [(j, (-1) ** (a * j))]

    def moment(table, j):
        return total(c * table[a][k] for a in parts for k, c in coeff(a, j))

    # Unweighted power sums U by spectral part.
    U = [[18 * max(1, (2 if a < 2 else 3) ** j) * var("u", a, j) for j in range(8)] for a in parts]
    for a in parts:
        test(U[a], tops[a])
    s.eq.append(U[0][0] + U[1][0] - 18 * s.one)
    if not dim:
        s.eq.append(U[2][0] - 9 * s.one)
    e = Form() if dim else U[2][1]
    s.eq.append(U[0][1] + e - U[1][1])
    # Majorization profiles, nonnegative on [0,11/10] and [0,3/2].
    for a in [0, 1]:
        seq = []
        for j in range(6):
            # integral of y^j (sum(x-y)+ - sum(z-3y)+ + e1[a=0])
            m = j + 2
            k = 3 ** (j + 1)
            row = k * U[a][m] - U[1 - a][m]
            if a == 0 and not dim:
                row = 10 ** (j + 1) * row + k * m * 11 ** (j + 1) * e
                factor = 10 ** (j + 1)
            else:
                factor = 1
            # Auxiliary sequence with regular scale for the PSD tests.
            b = 128 * var("gap", a, j)
            s.eq.append(row - (factor * k * m * (j + 1)) * b)
            seq.append(b)
        # The e term is integrated to 11/10 even in a narrower window.
        test(seq, (11, 15)[a])

    # Degree-conditioned spectral weights of the reduced event.
    @lru_cache(None)
    def W(d, w):
        return 10 * entry(d, w) - t[d]

    ds = sorted(t)
    roots = [[Form() for _ in range(7)] for a in parts]
    for d in ds:
        if d > d[::-1]:
            continue
        mult = 3 if d == d[::-1] else 6
        V = [[10 * (2 if a < 2 else 3) ** j * var("v", d, a, j) for j in range(7)] for a in parts]
        for a in parts:
            test(V[a], tops[a])
            for j in range(7):
                roots[a][j].add(V[a][j], mult)
        for j in range(7):
            s.eq.append(moment(V, j) - total(c * W(d, w) for w, c in power(j)))
    for a in parts:
        for j in range(7):
            s.eq.append(
                2 * roots[a][j]
                - (0 if a == 2 else 3) * U[a][j]
                - (-1 if a == 1 else 1) * U[a][j + 1]
            )

    # The kernel is sum |(P_i)_{st}|^2 with the scalar part F/3 removed.
    # Its marginal is (9-s^2)/12 and only diagonal entries have changed.
    @lru_cache(None)
    def K(a, b, i, j):
        if (a, b, i, j) > (b, a, j, i):
            return K(b, a, j, i)
        return 27 * (2 if a < 2 else 3) ** i * (2 if b < 2 else 3) ** j * var("k", a, b, i, j)

    def local(a, i, j):
        # x^i s^j
        return total(c * U[a][i + k] for k, c in coeff(a, j))

    for a in parts:
        for j in range(6):
            s.eq.append(12 * total(K(a, b, j, 0) for b in parts) - 9 * U[a][j] + local(a, j, 2))
    for i in (1, 2):
        for j in range(i, 6 - i):
            g = total(
                c * h * K(a, b, k, l)
                for a in parts
                for b in parts
                for k, c in coeff(a, i)
                for l, h in coeff(b, j)
            )
            h = total(
                c * z * W(d, x + "a" + y) for x, c in power(i) for y, z in power(j) for d in ds
            )
            s.eq.append(
                12 * g
                + 9 * moment(U, i + j)
                + 6 * moment(U, i + j + 1)
                + moment(U, i + j + 2)
                - 36 * h
            )

    # Both families of Hilbert-Schmidt Gram matrices, for P_i and I-P_i.
    keys = [(a, i) for a in parts for i in range(3)]

    def val(a, i, b, j, sgn):
        z = 12 * K(a, b, i, j)
        if a == b:
            z = z + 9 * U[a][i + j] + 6 * sgn * local(a, i + j, 1) + local(a, i + j, 2)
        return z

    for sign in (-1, 1):
        s.blocks.append([[val(a, i, b, j, sign) for a, i in keys] for b, j in keys])
    # Positivity of the bivariate measures on each pair of intervals.
    for a in parts:
        for b in parts:
            if a > b:
                continue
            keys = [(i, j) for i in range(3) for j in range(3 - i)]
            for u, v in [(1, 0)] if a == b else [(1, 0), (0, 1)]:
                for high in (False, True):

                    def lift(i, j):
                        x = K(a, b, i + u, j + v)
                        if high:
                            top = tops[a if u else b]
                            if type(top) is int:
                                return top * K(a, b, i, j) - 10 * x
                            end = top / 10
                            return end.numerator * K(a, b, i, j) - end.denominator * x
                        return x

                    s.blocks.append([[lift(i + k, j + l) for i, j in keys] for k, l in keys])
    # Two distinct unmarked eigenvalues sum to at least -2.
    keys = [(i, j) for i in range(2) for j in range(2 - i)]

    def gap(i, j):
        def B(i, j):
            return K(1, 1, i + 2, j) - 2 * K(1, 1, i + 1, j + 1) + K(1, 1, i, j + 2)

        return 2 * B(i, j) - B(i + 1, j) - B(i, j + 1)

    s.blocks.append([[gap(i + k, j + l) for i, j in keys] for k, l in keys])


    extremes.opposite(s, K)
    if window is not None:
        extremes.separate_maximum(s, window, U[1])
        extremes.localize(s, limits, W, ds, dim=dim)


def tangents(s):
    """Prop. 3.48ab. Only for dimension nineteen."""
    from math import lcm
    from fractions import Fraction as F

    D, C, Q = [32 * s.var("four", "sum", c) for c in "DCQ"]
    X = 32 * s.var("four", "fifth")
    e = s.one
    t = 4 * Q - 78 * e
    r = 6 * e - 3 * t
    h = 16 * (D + 2 * C) - 4 * Q - 228 * e - 3 * r
    f = 2 * (160 * X - 16 * (D + 2 * C) + 8 * Q - 207 * e) - 3 * h
    for j in [1, -1]:
        for a in [F(3, 8) if j == 1 else F(4, 9), F(1, 2), F(11, 20), F(3, 5), F(2, 3), F(3, 4)]:
            c = F(40, 3) * a * a
            b = F(320, 27) * a**3
            u = lcm(c.denominator, b.denominator)
            s.pos.append(int(b * u) * t + j * int(c * u) * r - j * u * f)
