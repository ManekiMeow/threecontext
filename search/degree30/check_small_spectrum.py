"""Bound the loss of the note 127 dual assuming no 1e-6 < |s| < .999.

Only the original certificate and a small scalar envelope for signed words
are needed. See exclusions/133-stability.md for all analytic constants.
"""

import gzip
import json
from collections import Counter
from copy import copy
from fractions import Fraction as F
from math import lcm
from pathlib import Path

import coupled
import rank_two
import rootwords
from audit_h33 import psd_rank
from curvature import tables
from verify import residual
from verify_rank_two import error_cost

import variance19

SCALE = 10**27
FILE = Path(__file__).with_name("wordbound.json")


def global_cost(s, cert):
    """Check all pure trace rows after replacing the three trace variables."""
    unit = 0
    labels = tuple(s.ids["four", "sum", c] for c in "DCQ") + (s.ids["four", "fifth"],)
    D, C, Q, X = labels

    def support(f):
        return {i for i, x in f.items() if x}

    def values(t):
        return {unit: 1, D: t / 32, C: (F(155, 8) - t) / 64, Q: F(20, 32), X: F(9, 128)}

    end = [values(x) for x in (F(0), F(68749, 50000))]

    def value(f, m):
        return sum(x * m[i] for i, x in f.items() if x)

    cost = F(0)
    for typ, rows in [("equalities", s.eq), ("nonnegative", s.pos)]:
        for x, f in zip(cert[typ], rows, strict=True):
            keys = support(f)
            if not keys.intersection(labels):
                continue
            if keys <= set(end[0]):
                for m in end:
                    if typ == "equalities":
                        assert value(f, m) == 0
                    else:
                        assert value(f, m) >= 0
            else:
                cost += (
                    abs(x)
                    * (
                        F("2.1") * abs(f.get(Q, 0))
                        + F("2.7") * abs(f.get(C, 0))
                        + F(".012") * abs(f.get(X, 0))
                    )
                    / 32
                )
    for g in s.blocks:
        keys = set().union(*(support(f) for row in g for f in row))
        if not keys.intersection(labels):
            continue
        assert keys <= set(end[0])
        for m in end:
            M = [[value(f, m) for f in row] for row in g]
            k = lcm(*(x.denominator for row in M for x in row))
            psd_rank([[int(k * x) for x in row] for row in M])
    return cost


def sections(s):
    """Confirm zero-based positions used below, including all rank-two calls."""
    c = copy(s)
    c.ids = dict(s.ids)

    def confirm(fn, offsets, *args, **kw):
        c.blocks = []
        c.pos = []
        c.eq = []
        ret = fn(c, *args, **kw)
        for typ, u in zip(("pos", "eq", "blocks"), offsets, strict=True):
            a, b = getattr(s, typ), getattr(c, typ)
            assert a[u : u + len(b)] == b
        return ret

    confirm(variance19.apply, (48651, 0, 3126), enhanced=True, cap=rank_two.cap)
    confirm(coupled.apply, (48708, 12408, 3183), dim=True, cap=rank_two.cap)
    # End of coupled's local matrices. Then 57 local pencil blocks and
    # five spectral blocks. The last of each local triple is the lower cut.
    assert len(c.blocks) == 1776
    offset = 1776 - 62 - 45
    assert [len(g) for g in c.blocks[offset : offset + 45]] == [2, 3, 3] * 15
    a = confirm(rootwords.apply, (64525, 13212, 8038), dim=True)
    assert [len(g) for g in c.blocks[:105]] == [15, 7, 7, 3, 2, 2, 2] * 15
    confirm(rank_two.words, (64612, 13289, 0), a)
    assert len(c.pos) == 90 and len(c.eq) == 225
    confirm(rank_two.apply, (64702, 14033, 0))
    assert len(c.pos) == 5419 and len(c.eq) == 3 and c.ids == s.ids


def capdata(d):
    a, b = rank_two.cap(d, True)
    deriv = F(0)
    if min(d) == 1:
        deriv = F(".45")
    if min(d) == 2 and max(d) != 7:
        deriv = F(".42")
    upper = F(a, b) + F(".005")
    return a, b, deriv, upper


def cap_cost(s, cert):
    ds = sorted(tables(s)[0])
    lhs = cert["nonnegative"]
    coeff = Counter()
    # variance19: t times the cap slack and individual sector costs.
    i = 48651
    for d in ds:
        if d > d[::-1]:
            continue
        a, b, k, upper = capdata(d)
        m = lhs[i] * upper
        i += 1
        sides = [*d, 11 - sum(d)]
        maxq = 0
        for v in ([d[0]] if d[0] == d[1] else list(d)) + [11 - sum(d)]:
            maxq = max(maxq, 10 * v * lhs[i])
            i += 1
        slack = max(0, 1 - sum(F(9 * a, 10 * b * v) for v in sides))
        coeff[d] = k * b * (m + slack * maxq)
    assert i == 48708
    j = 64612
    diag = Counter()
    for d in ds:
        if d > d[::-1]:
            continue
        a, b, k, upper = capdata(d)
        v = 0
        for h, r in enumerate([F(16), F(16)]):
            v += (
                r * lhs[j + h]
                + r * F("1.12") * lhs[j + h + 2]
                + max(a * r, F("10.1") * k * b) * lhs[j + h + 4]
            )
        j += 6
        diag[d] = v
    assert j == 64702

    # Coupled nonedges. Assign both endpoints' charges to first-root positions.
    seen = set()
    i = 48708 + 3 * len(diag)
    w = Counter()
    profiles = set()
    for dest in (0, 1):
        for p in s.rows(dest):
            assert (dest, p.counts) not in profiles
            profiles.add((dest, p.counts))
            if p.edges:
                continue
            label, _ = coupled.pair_names(p, dest)
            key = dest, label
            if key in seen:
                continue
            seen.add(key)
            d, e = p.degree(), p.degree(1)
            a, b, k, u = capdata(d)
            h, l, jj, v = capdata(e)
            rev = p.renamed(True, False)
            w[dest, p.counts] += k * b * (h * lhs[i] + v * lhs[i + 1])
            w[dest, rev.counts] += jj * l * (a * lhs[i] + u * lhs[i + 2])
            i += 3
            n = p.counts[1 + dest][2]
            m = 0 if dest else p.counts[2][2]
            nd = label[0]
            selfdual = not dest and n == m and tuple(sorted((d[::-1], e[::-1]))) == nd
            i += int(n > 0) + int(m > 0 and not selfdual) + int(n + m == 0)
    assert i == 56201

    # Radial error. Count every orbit of ordered pairs in each arrangement.
    seen = set()
    cost = Counter()
    reps = Counter()
    for dest in [0, 1]:
        for p in s.rows(dest):
            d, e = p.degree(), p.degree(1)
            kind = "edge" if p.edges else "other" if dest else "same"
            key = tuple(sorted((d, e))) if p.edges else (dest, coupled.pair_names(p, dest)[0])
            reps[kind, key] += 1
    for kind, key, d, _, _ in rank_two.charges(s):
        if (kind, key) in seen:
            continue
        seen.add((kind, key))
        coverage = (1 if d == d[::-1] else 2) if kind == "self" else reps[kind, key]
        flag = "cross" if kind in ("other", "edge") else kind
        cost[flag] = max(
            cost[flag], (F("20.5") if kind == "self" else F("2.05")) * lhs[j] / coverage
        )
        j += 1

    # Additional rank_two cap costs for all profiles.
    for dest in [0, 1]:
        for p in s.rows(dest):
            d = p.degree()
            if min(d) >= 3:
                continue
            a, b, k, u = capdata(d)
            v = lhs[j]
            j += 1
            if p.edges:
                v += lhs[j] + F("1.12") * lhs[j + 1]
                j += 2
            w[dest, p.counts] += k * b * v
    assert j == len(lhs)
    assert set(w) <= profiles
    bad = Counter()
    for dest in [0, 1]:
        for p in s.rows(dest):
            d = p.degree()
            if min(d) >= 3:
                continue
            v = F(w[dest, p.counts])
            if not dest:
                v = (v + w[dest, p.renamed(False, True).counts]) / 2
            key = dest, d, bool(p.edges)
            bad[key] = max(bad[key], v)
    for d in ds:
        coeff[d] += (
            bad[0, d, False] + F(d[0], 10) * bad[1, d, True] + F(10 - d[0], 10) * bad[1, d, False]
        )
    for d in ds:
        if d > d[::-1]:
            continue
        a, b, k, u = capdata(d)
        safe = 1 - F(9, 10) * u
        add = 0 if k == 0 else F(coeff[d] + coeff[d[::-1]], 20) / safe
        tot = add + F(diag[d], 10 * (1 if d == d[::-1] else 2))
        cost["caps"] = max(cost["caps"], tot)
    return sum(cost.values())


def word_cost(s, cert):
    """Small rational PSD envelopes for the compressed equations and lower frame tests."""
    ds = sorted(tables(s)[0])
    W = rootwords.words(3)
    V = rootwords.words(2)
    assert W[:3] == ["", "b", "c"] and W[:7] == V and len(W) == 15
    M = len(W)
    ix = [W.index(rootwords.flip(u)) for u in W]
    weights = {d: [0] * M for d in ds}
    mats = {d: [[0] * M for _ in W] for d in ds}
    # Average over the two orders of the unused contexts. Both tables
    # have a common denominator 2*SCALE after this loop.
    for i, d in enumerate(d for d in ds if d <= d[::-1]):
        e = d[::-1]
        for j in range(M):
            z = cert["equalities"][13289 + i * M + j]
            weights[d][j] += z
            weights[e][ix[j]] += z
        for b, n in ((3183 + 1776 - 62 - 45 + 3 * i + 2, 3), (8038 + 7 * i + 2, 7)):
            lower = cert["factors"][b]
            assert len(lower) == n
            for j, row in enumerate(lower):
                for k, col in enumerate(lower):
                    z = sum(a * b0 for a, b0 in zip(row, col))
                    mats[d][j][k] += z
                    mats[e][ix[j]][ix[k]] += z
    cost = 0
    # Absolute cubic errors from -b, the small directions and a above 1.
    other = F(60, 1000) * sum(max(abs(w[j]) for w in weights.values()) for j in range(M)) / 2
    cost += other
    envelopes = json.loads(FILE.read_text())
    for t, (diag, rows) in zip((-1, 1), envelopes, strict=True):
        assert all(type(z) is int for z in diag)
        cost += (diag[0] + F(1001, 2000) * sum(diag[1:])) * SCALE * (F("1.03") if t == -1 else F(1))
        assert len(diag) == M and min(diag) >= 0
        b0 = (F("3.995"), F(4)) if t == -1 else (F(4, 3),)
        p0 = F(5, 2) if t == -1 else F(0)
        eye = range(M)
        D = [[int(w == v) * t - int(bool(w) and w[1:] == v) for w in W] for v in V]
        for d, row in zip(ds, rows, strict=True):
            assert len(row) == 7 and all(type(z) is int for z in row)
            # 100 L = h e0^T + 400 D
            L = [[400 * x + (r if not j else 0) for j, x in enumerate(v)] for r, v in zip(row, D)]
            for delta in (0, 104 if t == -1 else -100):
                A = [
                    [200000 * x + delta * int(i == j) for j, x in enumerate(v)]
                    for i, v in enumerate(D)
                ]
                Z = [
                    [sum(a[i] * l[j] + l[i] * a[j] for a, l in zip(A, L)) for j in eye] for i in eye
                ]
                for beta in b0:
                    # Clear denominators by 4*SCALE*600.
                    M0 = [
                        [
                            4 * SCALE * 600 * diag[i] * int(i == j)
                            + Z[i][j] * (4 * SCALE * 600 // 20000000)
                            - int(600 * beta)
                            * (weights[d][i] * int(j == 0) + weights[d][j] * int(i == 0))
                            - int(1200 * p0) * mats[d][i][j]
                            for j in eye
                        ]
                        for i in eye
                    ]
                    psd_rank(M0)
    return cost


def check(s, cert):
    constant, errors = residual(s, cert)
    margin = -(constant + error_cost(s, errors))
    assert margin == 2779153997331657295470347155
    sections(s)
    costs = [global_cost(s, cert), cap_cost(s, cert), word_cost(s, cert)]
    bounds = [-(-x // SCALE) for x in costs]
    print("Rounded losses per unit gap in units of 10^27", bounds)
    assert sum(bounds) * SCALE < 1000 * margin
    assert bounds == [106, 972, 1622]
    print("Some eigenvalue satisfies 1/1000000 < |s| < 999/1000.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    from verify_rank_two import FILE as DUAL
    from whole import problem

    check(problem(involution=True), json.loads(gzip.decompress(DUAL.read_bytes())))
