"""Direct labelled sums for the triple rows, compared with the values of the coded rows.
Each check_* returns the number of comparisons. All sums are averages over the physical
orders with the sizes o, and plain sums over the labelled events."""
from collections import defaultdict
from itertools import combinations
import numpy as np
from enum_lists import my_score

import joint_triples
import joint_triples_cycles
import joint_triples_outside
import joint_triples_stars
import joint_triples_amplitude
import joint_triples_paths
import joint_triples_private
import joint_triples_threshold
import joint_triples_witness
import joint_triples_packing

TOL = 1e-8


class Tally:
    def __init__(self):
        self.n = self.nz = 0
        self.worst = 0.0
        self.least = {}

    def same(self, x, y, tag=""):
        x, y = np.asarray(x, float), np.asarray(y, float)
        assert x.shape == y.shape, (tag, x.shape, y.shape)
        err = np.max(abs(x - y) / (1 + abs(x))) if x.size else 0
        self.worst = max(self.worst, err)
        assert err < TOL, (tag, err, x, y)
        self.n += x.size
        self.nz += int(np.count_nonzero(abs(y) > 1e-9))

    def nonneg(self, x, tag):
        self.least[tag] = min(self.least.get(tag, np.inf), float(x))
        assert x > -TOL, (tag, x)


def deficits(D):
    return 10 - 90 * D.p


def gram(D, cols, scale=10.0):
    X = np.array(cols).T
    return scale * (X.conj().T @ D.G @ X).real


def orders(D, o):
    return D.orders[o], 1.0 / len(D.orders[o])


def check_lists(D, s, V, T):
    """joint_triples.py:51 and joint_triples_outside.py:33"""
    dv = deficits(D)
    direct = {}
    for o in s.views:
        if o[2] != 10:
            continue
        qs, w = orders(D, o)
        for restrict in (False, True):
            tot = np.zeros(3)
            for q in qs:
                A, B, C = q
                H = {y: len(D.L(y, C)) == 4 and (not restrict or len(D.L(y, B)) == 3) for y in D.ctx[A]}
                for i in D.ctx[B]:
                    count = 0
                    away = np.zeros(D.n)
                    for y, z in combinations(sorted(D.L(i, A)), 2):
                        Sy, Sz = D.L(y, C), D.L(z, C)
                        r = my_score(len(Sy), len(Sz), len(Sy & Sz), H[y], H[z])
                        count += r
                        away[list(D.sym[C] - Sy - Sz)] += r
                    if len(D.L(i, A)) >= 3 and len(D.L(i, C)) >= 3:
                        T.nonneg(count, "lists at i")
                        T.nonneg(away.min(), "lists outside at i,v")
                    tot += w * np.array([count, dv[i] * count, dv @ away])
            direct[o, restrict] = tot
    low = min(min(D.deg(i, *[c for c in range(3) if i not in D.sym[c]])) for i in range(D.n))
    for o, restrict, count, deficit in joint_triples.rows(s):
        if low >= 3:
            T.same([V(count), V(deficit)], direct[o, restrict][:2], "triples")
            T.nonneg(V(count), "triples count")
            T.nonneg(V(deficit), "triples deficit")
    for o, restrict, row in joint_triples_outside.rows(s):
        if low >= 3:
            T.same(V(row), direct[o, restrict][2], "outside")
            T.nonneg(V(row), "outside")


def check_cycles(D, s, V, T):
    dv = deficits(D)
    seen = set()
    for o, row in joint_triples_cycles.rows(s):
        seen.add(o)
        a, b, c = o
        qs, w = orders(D, o)
        tot = 0.0
        for A, B, C in qs:
            for y, z in combinations(D.ctx[A], 2):
                common = sorted(D.L(y, B) & D.L(z, B))
                U = D.L(y, C) | D.L(z, C)
                for i, j in combinations(common, 2):
                    W = D.L(i, C) | D.L(j, C)
                    assert not U & W
                    rest = list(D.sym[C] - U - W)
                    tot += w * dv[rest].sum()
        T.same(V(row), tot, "cycles")
        T.nonneg(V(row), "cycles")
    assert seen == {o for o in s.views if o[0] <= o[1]}


def check_stars(D, s, V, T):
    for (o, d, tag, kind), left, right in joint_triples_stars.sides(s):
        qs, w = orders(D, o)
        tot = 0.0
        for q in qs:
            A, B, C = q
            for i in D.ctx[A]:
                if D.deg(i, B, C) != d:
                    continue
                end = np.zeros(D.n, complex)
                paths = 0
                for y in D.L(i, B):
                    for z in D.L(y, A if kind == "ABA" else C):
                        if z != i:
                            end[z] += 1
                            paths += 1
                if tag == 1 or tag == 2:
                    val = 10 * D.p[list(D.L(i, q[tag]))].sum() * paths
                elif tag == "projected":
                    x = D.P(C, D.f(i))
                    val = 10 * D.re(x, x) * paths
                else:
                    x = {"SB": lambda: D.S(D.L(i, B)), "SC": lambda: D.S(D.L(i, C)),
                         "PC": lambda: D.P(C, D.f(i))}[tag]()
                    val = 10 * D.re(x, end)
                tot += w * val / o[0]
        T.same([V(left), V(right)], [tot, tot], ("stars", o, d, tag, kind))


def check_amplitude(D, s, V, T, real=False):
    for o in s.views:
        labels, tags, low, block = joint_triples_amplitude.matrix(s, o)
        got = V.mat(block)
        a, b, c = o
        qs, w = orders(D, o)
        n = len(labels)
        want = np.zeros_like(got)
        L = c - low
        for A, B, C in qs:
            for i in D.ctx[B]:
                h = D.deg(i, A, C)
                if not h[0]:
                    continue
                k = h[1]
                assert k >= low
                free = sorted(D.sym[C] - D.L(i, C))
                X = np.zeros((2 * n + len(tags), L), complex)
                for r, v in enumerate(free):
                    for y in D.L(i, A):
                        if v in D.N[y]:
                            e = labels.index(D.deg(y, B, C))
                            X[e, r] += np.sqrt(10 * D.p[i])
                            X[n + e, r] += np.sqrt(10 / D.p[i]) * D.G[i, y]
                    if h in tags:
                        X[2 * n + tags.index(h), r] = np.sqrt(10 * D.p[i])
                for y in D.L(i, A):
                    assert D.L(y, C) <= set(free)
                # explicit pair differences
                M = sum(np.outer(X[:, r] - X[:, t], (X[:, r] - X[:, t]).conj())
                        for r in range(L) for t in range(r)).real
                want += w * M
        T.same(got, want, ("amplitude", o))
        T.nonneg(np.linalg.eigvalsh(got).min(), "amplitude eig")


def check_paths(D, s, V, T, real=False):
    for o in s.views:
        groups, block = joint_triples_paths.matrix(s, o)
        got = V.mat(block)
        qs, w = orders(D, o)
        want = np.zeros_like(got)
        for q in qs:
            A, B, C = q
            for i in D.ctx[A]:
                f = D.f(i)
                SB, SC = D.S(D.L(i, B)), D.S(D.L(i, C))
                cols = [D.psi, f, D.P(B, f), D.P(C, f), D.P(C, SB), D.P(B, SC)]
                for X, Y in ((B, C), (C, B)):
                    for K in (A, Y):
                        cols.append(sum((D.S(D.L(y, K)) for y in D.L(i, X)), np.zeros(D.n, complex)))
                for k, bits in groups:
                    X, Y = (B, C) if k == 0 else (C, B)
                    sel = [y for y in D.L(i, X)
                           if tuple(int(e >= 4) for e in D.deg(y, A, Y)) == bits]
                    cols.append(len(sel) * D.psi)
                    cols.append(D.S(sel))
                want += w * gram(D, cols)
        T.same(got, want, ("paths", o))
        if real:
            T.nonneg(np.linalg.eigvalsh(got).min(), "paths eig")


def check_private(D, s, V, T, real=False):
    dv = deficits(D)
    a_, w_ = None, None
    for o in s.views:
        A_, B_, C_ = o
        qs, w = orders(D, o)
        want = defaultdict(lambda: np.zeros((9, 9)))
        defs = defaultdict(lambda: np.zeros(9))
        removed = defaultdict(int)
        for A, B, C in qs:
            for x in D.ctx[A]:
                d = D.deg(x, B, C)
                for y in D.ctx[A]:
                    if y == x:
                        continue
                    R = D.L(x, B) - D.L(y, B)
                    U = D.L(y, C) - D.L(x, C)
                    for v in U:
                        t = D.L(x, B) & D.L(v, B)
                        assert t and t <= R, "maximality or triangle freedom"
                        single = min(len(R), len(U)) == 1
                        if single:
                            assert t == R
                            removed[d, len(t)] += 1
                            continue
                        cols = [D.psi, D.f(x), D.S(D.L(x, B)), D.S(D.L(x, C)), D.P(B, D.f(x)),
                                D.f(y), D.f(v), D.S(t), D.P(t, D.f(x))]
                        key = d, len(t)
                        want[key] += w * gram(D, cols)
                        BB, CC = D.sym[B], D.sym[C]
                        parts = [{x}, {y}, D.sym[A] - {x, y}, t, D.L(x, B) - t, BB - D.L(x, B),
                                 {v}, D.L(x, C), CC - D.L(x, C) - {v}]
                        defs[key] += w * np.array([dv[list(z)].sum() for z in parts])
        for key, block in joint_triples_private.rows(s, o):
            got = V.mat(block)
            T.same(got, want[key], ("private", o, key))
            rows = [V(r) for r in joint_triples_private.deficits(o, key, block)]
            T.same(rows, defs[key], ("private deficits", o, key))
            T.nonneg(min(rows), "private deficits")
            if real:
                T.nonneg(np.linalg.eigvalsh(got).min(), "private eig")
        T.least["private removed"] = T.least.get("private removed", 0) + sum(removed.values())


def check_threshold(D, s, V, T, real=False):
    dv = deficits(D)
    for o in s.views:
        qs, w = orders(D, o)
        total = defaultdict(lambda: np.zeros((7, 7)))
        cut = defaultdict(lambda: np.zeros((7, 7)))
        edges = defaultdict(lambda: np.zeros((6, 6)))
        dcut = defaultdict(lambda: np.zeros(8))
        dedge = defaultdict(lambda: np.zeros(7))
        for A, B, C in qs:
            for x in D.ctx[A]:
                d = D.deg(x, B, C)
                fixed = [D.psi, D.f(x), D.S(D.L(x, B)), D.S(D.L(x, C)), D.P(B, D.f(x))]
                for y in D.ctx[A]:
                    if y == x:
                        continue
                    R = D.L(x, B) - D.L(y, B)
                    U = D.L(y, C) - D.L(x, C)
                    G6 = gram(D, fixed + [D.f(y)])
                    ts = [len(D.L(x, B) & D.L(v, B)) for v in U]
                    slack = sum(ts) - max(len(R), len(U))
                    T.nonneg(slack, "coverage slack")
                    if U:
                        edges[d] += w * slack * G6
                        NB, NC = D.L(x, B), D.L(x, C)
                        parts = [{x}, {y}, D.sym[A] - {x, y}, NB, D.sym[B] - NB, NC, D.sym[C] - NC]
                        dedge[d] += w * slack * np.array([dv[list(z)].sum() for z in parts])
                    else:
                        assert not R
                    for v, t in zip(U, ts):
                        for k in range(2, d[0]):
                            if t <= k < len(R):
                                cut[d, k] += w * gram(D, fixed + [D.f(y), D.f(v)])
                                NB, NC = D.L(x, B), D.L(x, C)
                                parts = [{x}, {y}, D.sym[A] - {x, y}, NB, D.sym[B] - NB, NC,
                                         {v}, D.sym[C] - NC - {v}]
                                dcut[d, k] += w * np.array([dv[list(z)].sum() for z in parts])
        for key, block in joint_triples_threshold.rows(s, o):
            d, kind, k = key
            got = V.mat(block)
            if kind == "total":
                T.same(got, np.zeros((7, 7)), ("threshold total", o, d))
                continue
            want, defs = (cut[d, k], dcut[d, k]) if kind == "cut" else (edges[d], dedge[d])
            T.same(got, want, ("threshold", o, key))
            rows = [V(r) for r in joint_triples_threshold.deficits(o, key, block)]
            T.same(rows, defs, ("threshold deficits", o, key))
            T.nonneg(min(rows), "threshold deficits")
            if real:
                T.nonneg(np.linalg.eigvalsh(got).min(), "threshold eig")


def check_witness(D, s, V, T, real=False):
    dv = deficits(D)
    for o in s.views:
        qs, w = orders(D, o)
        want = defaultdict(lambda: np.zeros((8, 8)))
        defs = defaultdict(lambda: np.zeros(8))
        for A, B, C in qs:
            for x in D.ctx[A]:
                d = D.deg(x, B, C)
                NB, NC = D.L(x, B), D.L(x, C)
                f = D.f(x)
                for i in NB:
                    for v in D.sym[C] - NC - D.L(i, C):
                        m = len(D.L(i, A) & D.L(v, A))
                        T.nonneg(m - 1, "witness lower")
                        T.nonneg(len(D.L(v, A)) - m, "witness upper")
                        cols = [D.psi, f, D.S(NB), D.S(NC), D.P(B, f), D.f(i), D.f(v), D.P([i], f)]
                        g = gram(D, cols)
                        parts = [{x}, D.sym[A] - {x}, {i}, NB - {i}, D.sym[B] - NB, NC, {v},
                                 D.sym[C] - NC - {v}]
                        z = np.array([dv[list(p)].sum() for p in parts])
                        for tag, c in (("lower", m - 1), ("upper", len(D.L(v, A)) - m)):
                            want[d, tag] += w * c * g
                            defs[d, tag] += w * c * z
        for key, block in joint_triples_witness.rows(s, o):
            got = V.mat(block)
            T.same(got, want[key], ("witness", o, key))
            rows = [V(r) for r in joint_triples_witness.deficits(o, key, block)]
            T.same(rows, defs[key], ("witness deficits", o, key))
            T.nonneg(min(rows), "witness deficits")
            if real:
                T.nonneg(np.linalg.eigvalsh(got).min(), "witness eig")


def check_packing(D, s, V, T, k=3):
    dv = deficits(D)

    def d_(x):
        return dv[list(x)].sum()
    for o, view in s.views.items():
        a, b, c = o
        if c != 10:
            continue
        qs, w = orders(D, o)
        limits = tuple(sorted({p.degree()[0] for p in view.rows(0)}))
        if min(p.degree(1)[1] for p in view.rows(1) if p.edges) < k:
            continue
        for h in (4, 5):
            sz = c - k - h
            base = np.zeros(5)
            linear = {t: np.zeros(5) for t in limits}
            pairs = {t: np.zeros(5) for t in limits}
            for A, B, C in qs:
                CC = D.sym[C]
                for i in D.ctx[B]:
                    I = D.L(i, C)
                    ys = sorted(D.L(i, A))
                    # base and marks, directly from the note
                    if len(I) == k:
                        for x in ys:
                            X = D.L(x, C)
                            if len(X) != h:
                                continue
                            TT = CC - X - I
                            assert len(TT) == sz
                            e = np.array([dv[i], d_(CC - TT), d_(I), d_(CC - TT), d_(X)])
                            base += w * e
                            for t in limits:
                                marks = [y for y in ys if y != x and len(D.L(y, B)) <= t
                                         and D.L(y, C) - X == TT and len(D.L(y, C) & X) <= 1]
                                m = np.zeros(5)
                                for y in marks:
                                    Y = D.L(y, C)
                                    m += [dv[i], d_(CC - TT), d_(I), d_(CC - Y), d_(X - Y)]
                                linear[t] += w * m
                                # pointwise: the charged pairs of this edge
                                ch = np.zeros(5)
                                for y, z in combinations(marks, 2):
                                    Y, Z = D.L(y, C), D.L(z, C)
                                    assert Y & Z == TT and len(Y - Z) <= 1 and len(Z - Y) <= 1
                                    RR = CC - (Y | Z)
                                    ch += [dv[i], d_(CC - (Y & Z)), d_(RR), d_(RR), d_(RR)]
                                for j in (1, 2):
                                    T.nonneg((ch + (j * (j + 1) // 2) * e - j * m).min(), "packing at edge")
                    for y, z in combinations(ys, 2):
                        Y, Z = D.L(y, C), D.L(z, C)
                        if len(Y & Z) == sz and len(Y - Z) <= 1 and len(Z - Y) <= 1:
                            RR = CC - (Y | Z)
                            e = np.array([dv[i], d_(CC - (Y & Z)), d_(RR), d_(RR), d_(RR)])
                            for t in limits:
                                if max(len(D.L(y, B)), len(D.L(z, B))) <= t:
                                    pairs[t] += w * e
            gb, gl, gp = joint_triples_packing.parts(view, h, k, limits)
            T.same([V(x) for x in gb], base, ("packing base", o, h))
            for t in limits:
                T.same([V(x) for x in gl[t]], linear[t], ("packing linear", o, h, t))
                T.same([V(x) for x in gp[t]], pairs[t], ("packing pairs", o, h, t))
            for (t, j, i), row in joint_triples_packing.rows(view, h, k, limits):
                T.same(V(row), pairs[t][i] + j * (j + 1) // 2 * base[i] - j * linear[t][i], "packing row")
                T.nonneg(V(row), "packing row")


ALL = [check_lists, check_cycles, check_stars, check_amplitude, check_paths, check_private,
       check_threshold, check_witness, check_packing]
